import os
import sys
import argparse
import logging
import shutil
import pandas as pd
from modules import (
    utils, input_validation, qc_trimming, alignment, deduplication,
    quantification, te_analysis, reporting, post_alignment_qc,
    transcriptome_assembly, te_classification, gtf_parser
)


def merge_featurecounts_files(samples_data_list, config):
    logging.info("Starting merging of featureCounts files...")

    fc_files = [
        {'path': s['featurecounts_path'], 'sample_id': s['sample_id']}
        for s in samples_data_list
        if s.get('featurecounts_path') and os.path.exists(s['featurecounts_path'])
    ]

    if not fc_files:
        raise utils.PipelineError("No featureCounts files available for merging.")

    id_cols = ['Geneid', 'Chr', 'Start', 'End', 'Strand', 'Length']
    merged_df = None

    for file_info in fc_files:
        df = pd.read_csv(file_info['path'], sep='\t', comment='#')

        if file_info['sample_id'] not in df.columns:
            if len(df.columns) < len(id_cols) + 1:
                raise utils.PipelineError(
                    f"Unexpected column count in {file_info['path']} for sample {file_info['sample_id']}"
                )
            df.rename(columns={df.columns[-1]: file_info['sample_id']}, inplace=True)

        missing_cols = set(id_cols) - set(df.columns)
        if missing_cols:
            raise utils.PipelineError(
                f"Missing required columns {missing_cols} in {file_info['path']}"
            )

        df_subset = df[id_cols + [file_info['sample_id']]]
        merged_df = df_subset if merged_df is None else pd.merge(
            merged_df, df_subset, on=id_cols, how='outer'
        )

    sample_cols = [col for col in merged_df.columns if col not in id_cols]
    for col in sample_cols:
        merged_df[col] = pd.to_numeric(merged_df[col], errors='coerce').fillna(0).astype(int)

    output_dir = os.path.join(config['output_dir'], "gene_counts_merged")
    os.makedirs(output_dir, exist_ok=True)
    output_path = os.path.join(output_dir, "merged_gene_counts.featureCounts.txt")

    merged_df.to_csv(output_path, sep='\t', index=False)
    logging.info(f"Successfully merged featureCounts files to: {output_path}")
    return output_path


def setup_pipeline(args):
    config = utils.load_config(args.config)
    
    if args.output_dir:
        config['output_dir'] = os.path.abspath(args.output_dir)
    elif 'output_dir' not in config:
        raise utils.PipelineError(
            "No output directory specified. Please either:\n"
            "  1. Add 'output_dir' to your YAML config file, or\n"
            "  2. Provide --output_dir as a command-line argument"
        )
    
    os.makedirs(config['output_dir'], exist_ok=True)
    
    log_file = os.path.join(
        config['output_dir'], 
        config.get('pipeline_log_file', 'pipeline_execution.log')
    )
    utils.setup_logging(log_file)
    
    logging.info(f"RNA-seq pipeline started with config: {args.config} and samplesheet: {args.samplesheet}")
    logging.info(f"Output directory: {config['output_dir']}")

    samples_df = input_validation.validate_samplesheet(args.samplesheet, config)

    has_fastq_input = any(
        not (pd.notna(row.get('bam')) and str(row.get('bam')).strip())
        for _, row in samples_df.iterrows()
    )
    config['_has_fastq_input'] = has_fastq_input

    input_validation.validate_config(config, has_fastq_input=has_fastq_input)
    
    config['original_samplesheet_path'] = os.path.abspath(args.samplesheet)
    
    return config, samples_df.to_dict('records')


def prepare_star_index(config):
    if not config.get('run_alignment', True):
        return
    
    if not config.get("star_genome_dir"):
        config["star_genome_dir"] = os.path.join(config['output_dir'], "star_index")
        logging.info(f"STAR genome directory set to: {config['star_genome_dir']}")
    
    alignment.generate_star_index(config)
    
def prepare_sortmerna_index(config):
    if not config.get('run_rrna_removal', False):
        return

    logging.info("Checking SortMeRNA index...")
    sortmerna_opts = config.get('sortmerna_options', {})
    
    index_dir = config.get('sortmerna_index_dir') or sortmerna_opts.get('index_dir')
    if not index_dir:
        index_dir = os.path.join(config['output_dir'], "sortmerna_index")
        config['_internal_sortmerna_index_dir'] = index_dir 
    else:
        index_dir = os.path.abspath(index_dir)

    config['sortmerna_index_path'] = index_dir 
    os.makedirs(index_dir, exist_ok=True)

    idx_sub_dir = os.path.join(index_dir, 'idx')
    index_exists = os.path.isdir(idx_sub_dir) and bool(os.listdir(idx_sub_dir))
    should_overwrite = sortmerna_opts.get('overwrite_index', False) or config.get('overwrite', False)

    if index_exists and not should_overwrite:
        logging.info(f"Using existing SortMeRNA index at: {index_dir}")
        return

    logging.info(f"Building SortMeRNA index at: {index_dir}")
    
    cmd = [utils.get_tool_path("sortmerna", config)]
    
    db_paths = config.get('sortmerna_db_path', [])
    if isinstance(db_paths, str):
        db_paths = [db_paths]
    if not db_paths:
        raise utils.PipelineError("SortMeRNA is enabled, but no 'sortmerna_db_path' are specified in the config.")

    for db_path in db_paths:
        utils.check_file_exists(db_path, "SortMeRNA reference DB")
        cmd.extend(["--ref", db_path])
    
    cmd.extend(["--workdir", index_dir, "--index", "1"])
    
    try:
        utils.run_command(cmd, "SortMeRNA_Index_Build", index_dir)
        logging.info(f"SortMeRNA index successfully built in {index_dir}")
    except utils.PipelineError as e:
        logging.error(f"SortMeRNA index generation failed: {e}")
        if os.path.isdir(index_dir):
            shutil.rmtree(index_dir)
        raise
def prepare_bowtie2_index(config):
    if not config.get('run_transcriptome_assembly', False) or not config.get('eastr_options', {}).get('enable', False):
        return

    logging.info("Checking for Bowtie2 index for EASTR...")
    eastr_opts = config.get('eastr_options', {})
    
    bowtie2_index_prefix = config.get('bowtie2_index_prefix') or eastr_opts.get('bowtie2_index_prefix')
    if bowtie2_index_prefix:
        index_check_file = f"{bowtie2_index_prefix}.1.bt2"
        utils.check_file_exists(index_check_file, "Bowtie2 index provided in config")
        logging.info(f"Using provided Bowtie2 index: {bowtie2_index_prefix}")
        return

    index_dir = os.path.join(config['output_dir'], "bowtie2_index_eastr")
    os.makedirs(index_dir, exist_ok=True)
    
    index_prefix = os.path.join(index_dir, os.path.basename(config['genome_fasta']))
    config['eastr_options']['_internal_bowtie2_index_prefix'] = index_prefix
    
    index_check_file = f"{index_prefix}.1.bt2"
    should_overwrite = config.get('overwrite', False) or eastr_opts.get('overwrite_bowtie2_index', False)

    if os.path.exists(index_check_file) and not should_overwrite:
        logging.info(f"Using existing auto-generated Bowtie2 index: {index_prefix}")
        return
        
    logging.info(f"Building Bowtie2 index at: {index_prefix}")
    
    threads = utils.get_threads_for_tool('bowtie2_build', config, eastr_opts)
    cmd = [
        utils.get_tool_path("bowtie2-build", config),
        config['genome_fasta'],
        index_prefix,
        "--threads", str(threads)
    ]
    
    utils.run_command(cmd, "Bowtie2_Index_Build_EASTR", index_dir)
    utils.check_file_exists(index_check_file, "Bowtie2 index for EASTR")
    
    logging.info(f"Bowtie2 index for EASTR is ready at: {index_prefix}")

def prepare_bed_annotation(config, samples_data_list):
    if not config.get('check_strandness', False):
        return None, False

    bed_annotation_file = config.get('rseqc_bed_annotation')
    
    if not bed_annotation_file:
        detect_strand_opts = config.get('strandedness_detection_options', {})
        bed_annotation_file = detect_strand_opts.get('bed_annotation_file')
    
    gtf_file = config.get('genome_annotation_gtf')

    if bed_annotation_file:
        utils.check_file_exists(bed_annotation_file, "BED annotation file for strandedness detection")
        return bed_annotation_file, False

    if not gtf_file:
        raise utils.PipelineError(
            "Strandedness detection is enabled but no rseqc_bed_annotation or genome_annotation_gtf is provided."
        )

    temp_dir = os.path.join(config['output_dir'], "strandness_temp_files")
    os.makedirs(temp_dir, exist_ok=True)

    bed_annotation_file = os.path.join(temp_dir, "annotation_from_gtf.bed")
    logging.info(f"Creating BED annotation from GTF: {gtf_file} -> {bed_annotation_file}")
    
    gtf_parser.gtf_to_bed(gtf_file, ['exon'], bed_annotation_file)
    
    utils.check_file_exists(bed_annotation_file, "Generated BED annotation file")
    return bed_annotation_file, True


def process_all_samples(samples_data_list, config, bed_annotation_file):
    logging.info("=== Beginning sample processing ===")
    
    for sample in samples_data_list:
        sample_id = sample['sample_id']
        logging.info(f"--- Processing sample: {sample_id} ---")
        
        sample_output_dir = os.path.join(config['output_dir'], sample_id)
        os.makedirs(sample_output_dir, exist_ok=True)
        sample['sample_output_dir'] = sample_output_dir

        bam_input = str(sample.get('bam')).strip() if pd.notna(sample.get('bam')) else ""
        if bam_input:
            aligned_bam = os.path.abspath(bam_input)
            fq1_current = None
            fq2_current = None
            fastp_json_report = None
            log_final = None
            sample['fastp_stats'] = {
                'before_filtering_total_reads': 'N/A',
                'before_filtering_total_bases': 'N/A',
                'after_filtering_total_reads': 'N/A',
                'after_filtering_total_bases': 'N/A'
            }
            sample['star_log_stats'] = {
                'uniquely_mapped_reads_percent': 'N/A',
                'percent_of_reads_mapped_to_multiple_loci': 'N/A'
            }
            logging.info(f"Using BAM input for {sample_id}: {aligned_bam}")
        else:
            fq1_current, fq2_current, fastp_json_report = qc_trimming.process_sample_qc_trimming(
                sample, config, sample_output_dir
            )

            aligned_bam, log_final = alignment.run_star_alignment(
                sample_id, fq1_current, fq2_current, config,
                os.path.join(sample_output_dir, "alignment_star"), fastp_json_report
            )

        sample['processed_fq1'] = fq1_current
        sample['processed_fq2'] = fq2_current
        sample['fastp_json'] = fastp_json_report
        sample['aligned_bam'] = aligned_bam
        sample['star_log'] = log_final
        
        # Deduplication
        if bam_input:
            is_paired = quantification.FeatureCounter._is_paired_end(aligned_bam, config)
        else:
            is_paired = bool(fq2_current and pd.notna(fq2_current))
        dedup_bam = deduplication.process_deduplication(
            sample_id, aligned_bam, config,
            os.path.join(sample_output_dir, "deduplication"),
            is_paired=is_paired
        )
        sample['dedup_sorted_bam'] = dedup_bam
        
        eastr_bam = alignment.run_eastr_filtering(
            sample_id, dedup_bam, config,
            os.path.join(sample_output_dir, "eastr_output")
        )
        sample['eastr_filtered_bam_path'] = eastr_bam if eastr_bam != dedup_bam else None
        sample['final_bam_path'] = eastr_bam
        
        # Post-alignment QC + deepTools
        if config.get('run_bamcoverage', False):
            bamcov_dir = os.path.join(sample_output_dir, "bamcoverage")
            post_alignment_qc.run_deeptools_bamcoverage(sample_id, eastr_bam, config, bamcov_dir)
            sample['bamcoverage_dir'] = bamcov_dir
        
        # quantification
        featurecounts_file, sample = quantification.process_quantification_for_sample(
            sample, config, sample_output_dir, eastr_bam, bed_annotation_file
        )
        sample['featurecounts_path'] = featurecounts_file
        
        logging.info(f"Sample {sample_id} processing completed successfully.")
    
    logging.info("=== Sample processing complete ===")


def run_transcriptome_assembly(samples_data_list, config):
    if not config.get('run_transcriptome_assembly', False):
        return None
    
    try:
        merged_gtf, updated_samples = transcriptome_assembly.process_transcriptome_assembly(
            samples_data_list, config, config['output_dir']
        )
        if merged_gtf:
            config['_internal_merged_assembly_gtf'] = merged_gtf
            logging.info(f"Global merged transcriptome assembly GTF created at: {merged_gtf}")
        return merged_gtf
    except utils.PipelineError as e:
        logging.error(f"Transcriptome assembly failed: {e}")
        return None


def prepare_deseq2_counts(samples_data_list, config):
    analysis_types = str(config.get('deseq2_options', {}).get('analysis_type', "")).split(',')
    
    merged_gene_counts = None
    if config.get('run_quantification', True) and "genes" in analysis_types:
        try:
            merged_gene_counts = merge_featurecounts_files(samples_data_list, config)
        except utils.PipelineError as e:
            logging.error(f"Failed to merge featureCounts: {e}")
    
    return merged_gene_counts, analysis_types


def run_te_analysis_pipeline(samples_data_list, config):
    if not config.get('run_te_analysis', False):
        return None
    
    try:
        telocal_results = te_analysis.process_te_analysis(
            samples_data_list, config, config['output_dir']
        )
        
        if telocal_results:
            for i, sample in enumerate(samples_data_list):
                if sample['sample_id'] in telocal_results:
                    samples_data_list[i]['telocal_counts_path'] = telocal_results[sample['sample_id']]
        
        return config['output_dir'] if telocal_results else None
    except utils.PipelineError as e:
        logging.error(f"TE analysis failed: {e}")
        return None


def run_te_classification(samples_data_list, config):
    if not (config.get('run_te_classification', False) and 
            config.get('te_classification_options', {}).get('enable', False)):
        return None
    
    output_dir_name = config.get('te_classification_options', {}).get(
        'classification_output_dir_name', 'te_classification_results'
    )
    classification_dir = os.path.join(config['output_dir'], output_dir_name)

    if os.path.isdir(classification_dir) and not config.get('overwrite', False):
        logging.info(f"Output directory '{classification_dir}' already exists. Skipping TE classification.")
        return classification_dir
    
    samples_with_counts = [
        {
            'sample_id': s['sample_id'],
            'group': s.get('group'),
            'te_counts_path': s['telocal_counts_path']
        }
        for s in samples_data_list
        if s.get('telocal_counts_path') and os.path.exists(s['telocal_counts_path'])
    ]
    
    if not samples_with_counts:
        logging.warning("No valid TE count data for classification")
        return None
    
    try:
        results, stats = te_classification.run_te_classification_pipeline_new(
            samples_with_counts,
            config.get('_internal_merged_assembly_gtf'),
            config,
            config['output_dir']
        )
        
        logging.info("TE Classification completed")
        
        return classification_dir
    except utils.PipelineError as e:
        logging.error(f"TE Classification failed: {e}")
        return None


def run_single_te_classification_deseq2(classification_dir, config):
    logging.info("Starting single DESeq2 analysis for all TE classification steps...")

    output_dir = os.path.join(config['output_dir'], "TEs_differential_expression")

    if os.path.isdir(output_dir) and not config.get('overwrite', False):
        logging.info(f"Output directory '{output_dir}' already exists. Skipping single DESeq2 analysis for TE classification steps.")
        return

    os.makedirs(output_dir, exist_ok=True)

    script_dir = os.path.dirname(os.path.abspath(__file__))
    r_script = find_r_script(script_dir, "deseq2_te_classification_steps.R")

    if not r_script:
        logging.error("DESeq2 R script for TE steps not found")
        return

    deseq2_opts = config.get('deseq2_options', {})

    te_matrices_dir = os.path.join(classification_dir, "TE_matrices")
    input_dir = te_matrices_dir if os.path.exists(te_matrices_dir) else classification_dir
    
    input_files_pattern = "step2_keepAssemblyExons.cntTable"

    cmd = [
        utils.get_rscript_path(config), r_script,
        "--in_dir", input_dir,
        "--out_dir", output_dir,
        "--samplesheet", config['original_samplesheet_path'],
        "--control_group", str(deseq2_opts.get('control_group', 'control')),
        "--treatment_group", str(deseq2_opts.get('treatment_group', 'treatment')),
        "--alpha", str(deseq2_opts.get('alpha', 0.05)),
        "--svalue_cutoff", str(deseq2_opts.get('svalue_cutoff', 0.01)),
        "--lfc_threshold", str(deseq2_opts.get('lfc_threshold', 1.0)),
        "--input_files_pattern", input_files_pattern 
    ]
    if deseq2_opts.get('use_lfc_shrinkage', False):
        cmd.append("--use_lfc_shrinkage")

    try:
        utils.run_command(cmd, "DESeq2_Single_TE_Classification_Analysis", output_dir)
        logging.info("Single DESeq2 analysis for TE classification steps completed")
    except utils.PipelineError as e:
        logging.error(f"Single DESeq2 for TE classification steps failed: {e}")


def run_unfiltered_te_deseq2(samples_data_list, config):
    if not config.get('run_te_analysis', False) or not config.get('run_differential_expression', True):
        return

    logging.info("Starting DESeq2 analysis for unfiltered TE counts...")
    
    output_dir = os.path.join(config['output_dir'], "TEs_differential_expression")
    os.makedirs(output_dir, exist_ok=True)
    
    input_dir = os.path.join(output_dir, "unfiltered_TEs_inputs")
    os.makedirs(input_dir, exist_ok=True)
    
    files_prepared = False
    for sample in samples_data_list:
        if 'telocal_counts_path' in sample and os.path.exists(sample['telocal_counts_path']):
            src = sample['telocal_counts_path']
            dst = os.path.join(input_dir, f"{sample['sample_id']}.unfiltered_TEs.cntTable")
            if not os.path.exists(dst) or config.get('overwrite', False):
                if os.path.exists(dst):
                    os.remove(dst)
                try:
                    os.symlink(src, dst)
                except OSError:
                    shutil.copy(src, dst)
            files_prepared = True
            
    if not files_prepared:
        logging.warning("No TElocal counts found for unfiltered TE analysis.")
        return

    script_dir = os.path.dirname(os.path.abspath(__file__))
    r_script = find_r_script(script_dir, "deseq2_te_classification_steps.R")
    
    if not r_script:
        logging.error("DESeq2 R script for TE steps not found")
        return

    deseq2_opts = config.get('deseq2_options', {})
    
    cmd = [
        utils.get_rscript_path(config), r_script,
        "--in_dir", input_dir,
        "--out_dir", output_dir,
        "--samplesheet", config['original_samplesheet_path'],
        "--control_group", str(deseq2_opts.get('control_group', 'control')),
        "--treatment_group", str(deseq2_opts.get('treatment_group', 'treatment')),
        "--alpha", str(deseq2_opts.get('alpha', 0.05)),
        "--svalue_cutoff", str(deseq2_opts.get('svalue_cutoff', 0.01)),
        "--lfc_threshold", str(deseq2_opts.get('lfc_threshold', 1.0)),
        "--input_files_pattern", "unfiltered_TEs.cntTable"
    ]
    if deseq2_opts.get('use_lfc_shrinkage', False):
        cmd.append("--use_lfc_shrinkage")

    try:
        utils.run_command(cmd, "DESeq2_Unfiltered_TEs", output_dir)
        logging.info("DESeq2 analysis for unfiltered TEs completed")
        if os.path.isdir(input_dir):
            shutil.rmtree(input_dir)
            logging.info(f"Removed temporary input directory: {input_dir}")
    except utils.PipelineError as e:
        logging.error(f"DESeq2 for unfiltered TEs failed: {e}")


def find_r_script(script_dir, script_name):
    paths = [
        os.path.join(script_dir, "scripts", script_name),
        os.path.join(script_dir, script_name)
    ]
    for path in paths:
        if os.path.exists(path):
            return path
    return None


def run_main_deseq2(config, merged_gene_counts, analysis_types):
    if not config.get('run_differential_expression', True):
        return
    
    logging.info("Starting main differential expression analysis...")
    
    output_dir = os.path.join(config['output_dir'], "genes_differential_expression")

    if os.path.isdir(output_dir) and not config.get('overwrite', False):
        logging.info(f"Output directory '{output_dir}' already exists. Skipping main DESeq2 analysis.")
        return

    os.makedirs(output_dir, exist_ok=True)
    
    script_dir = os.path.dirname(os.path.abspath(__file__))
    r_script = find_r_script(script_dir, "deseq2_analysis.R")
    
    if not r_script:
        raise utils.PipelineError("Main DESeq2 R script not found")
    
    utils.check_file_exists(r_script, "Main DESeq2 R script")
    
    deseq2_opts = config.get('deseq2_options', {})
    cmd = build_main_deseq2_command(
        r_script, output_dir, config, deseq2_opts, 
        merged_gene_counts, analysis_types
    )
    
    try:
        utils.run_command(cmd, "DESeq2_Analysis_Main", output_dir)
        logging.info("Main DESeq2 analysis completed")
    except utils.PipelineError as e:
        logging.error(f"Main DESeq2 analysis failed: {e}")


def build_main_deseq2_command(r_script, output_dir, config, deseq2_opts, 
                            merged_gene_counts, analysis_types):
    filtered_analysis_types = [t for t in analysis_types if t.strip().lower() != "telocal"]
    
    cmd = [
        utils.get_rscript_path(config), r_script,
        "--samplesheet", config['original_samplesheet_path'],
        "--output_dir", output_dir,
        "--control_group", str(deseq2_opts.get('control_group', 'control')),
        "--treatment_group", str(deseq2_opts.get('treatment_group', 'treatment')),
        "--analysis_type", ','.join(filtered_analysis_types),
        "--alpha", str(deseq2_opts.get('alpha', 0.05)),
        "--svalue_cutoff", str(deseq2_opts.get('svalue_cutoff', 0.01)),
        "--lfc_threshold", str(deseq2_opts.get('lfc_threshold', 1.0)),
        "--min_count_sum_for_filtering", str(deseq2_opts.get('min_count_sum_for_filtering', 10)),
        "--min_samples_with_min_count", str(deseq2_opts.get('min_samples_with_min_count', 2)),
        "--min_count_per_sample_for_filtering", str(deseq2_opts.get('min_count_per_sample_for_filtering', 10))
    ]
    
    if deseq2_opts.get('use_lfc_shrinkage', False):
        cmd.append("--use_lfc_shrinkage")

    if "genes" in filtered_analysis_types:
        gene_counts = merged_gene_counts or config.get('explicit_merged_gene_counts_for_deseq')
        if gene_counts and os.path.exists(gene_counts):
            cmd.extend(["--merged_counts_file", gene_counts])
    
    if config.get('genome_annotation_gtf') and os.path.exists(config['genome_annotation_gtf']):
        cmd.extend(["--gtf_file", config['genome_annotation_gtf']])
    
    return cmd


def run_final_reporting(samples_data_list, config):
    if config.get('run_multiqc', True):
        reporting.run_multiqc(config, config['output_dir'])
    
    reporting.create_pipeline_summary_report(samples_data_list, config, config['output_dir'])


def cleanup_temp_files(config, bed_annotation_file, temp_bed_created):
    # Always clean up temporary files
    if temp_bed_created and bed_annotation_file and os.path.exists(bed_annotation_file):
        try:
            os.remove(bed_annotation_file)
            logging.info(f"Removed temporary BED file: {bed_annotation_file}")
        except OSError as e:
            logging.warning(f"Could not remove temporary BED file {bed_annotation_file}: {e}")

    temp_dir = os.path.join(config['output_dir'], "strandness_temp_files")
    if os.path.exists(temp_dir):
        try:
            shutil.rmtree(temp_dir)
            logging.info(f"Successfully removed temporary directory: {temp_dir}")
        except OSError as e:
            logging.warning(f"Could not remove temporary directory {temp_dir}: {e}")

def cleanup_final_files(samples_data_list, config):
    logging.info("Performing cleanup of temporary files and directories...")
    
    always_cleanup_dirs = []
    for sample in samples_data_list:
        sample_id = sample['sample_id']
        sample_output_dir = os.path.join(config['output_dir'], sample_id)
        
        # tmp directories to delete
        always_cleanup_dirs.extend([
            os.path.join(sample_output_dir, "sortmerna_processed", "temp_workdir"),
            os.path.join(sample_output_dir, "quantification", "fc_temp"),
            os.path.join(sample_output_dir, "quantification", "strand_inference_temp"),
            os.path.join(sample_output_dir, "eastr_output", sample_id),
            os.path.join(sample_output_dir, "eastr_output", "tmp"),
            os.path.join(sample_output_dir, "eastr_output", "stdout"),
        ])
    
    for path in always_cleanup_dirs:
        if os.path.isdir(path):
            try:
                shutil.rmtree(path)
                logging.debug(f"Removed temporary directory: {path}")
            except OSError as e:
                logging.warning(f"Could not remove temporary directory {path}: {e}")
    
    # proceed with additional cleanup if enabled
    if not config.get('cleanup_intermediate_files', False):
        logging.info("Skipping cleanup of intermediate files (cleanup_intermediate_files is false).")
        return

    logging.info("Performing cleanup of intermediate files (cleanup_intermediate_files is true)...")

    if config.get('cleanup_intermediate_files', False) and config.get('_internal_sortmerna_index_dir'):
        index_dir_to_clean = config['_internal_sortmerna_index_dir']
        if os.path.isdir(index_dir_to_clean):
            try:
                shutil.rmtree(index_dir_to_clean)
                logging.info(f"Removed auto-generated SortMeRNA index directory: {index_dir_to_clean}")
            except OSError as e:
                logging.warning(f"Could not remove SortMeRNA index directory {index_dir_to_clean}: {e}")
                
    if config.get('cleanup_intermediate_files', False):
        bowtie2_index_dir = os.path.join(config['output_dir'], "bowtie2_index_eastr")
        if os.path.isdir(bowtie2_index_dir) and config.get('eastr_options', {}).get('_internal_bowtie2_index_prefix'):
            try:
                shutil.rmtree(bowtie2_index_dir)
                logging.info(f"Removed auto-generated Bowtie2 index directory: {bowtie2_index_dir}")
            except OSError as e:
                logging.warning(f"Could not remove Bowtie2 index directory {bowtie2_index_dir}: {e}")

    for sample in samples_data_list:
        sample_id = sample['sample_id']
        sample_output_dir = os.path.join(config['output_dir'], sample_id)
        
        # to delete when cleanup_intermediate_files is true
        files_to_delete = [
            os.path.join(sample_output_dir, "trimmed_reads_fastp", f"{sample_id}_trimmed_R1.fq.gz"),
            os.path.join(sample_output_dir, "trimmed_reads_fastp", f"{sample_id}_trimmed_R2.fq.gz"),
            os.path.join(sample_output_dir, "umi_extracted_reads", f"{sample_id}_umi_extracted_R1.fq.gz"),
            os.path.join(sample_output_dir, "umi_extracted_reads", f"{sample_id}_umi_extracted_R2.fq.gz"),
            os.path.join(sample_output_dir, "sortmerna_processed", f"{sample_id}_non_rRNA_R1.fq.gz"),
            os.path.join(sample_output_dir, "sortmerna_processed", f"{sample_id}_non_rRNA_R2.fq.gz"),
            os.path.join(sample_output_dir, "sortmerna_processed", f"{sample_id}_rRNA_aligned_fwd.fq.gz"),
            os.path.join(sample_output_dir, "sortmerna_processed", f"{sample_id}_rRNA_aligned_rev.fq.gz"),
        ]

        for path in files_to_delete:
            if os.path.exists(path):
                try:
                    os.remove(path)
                    logging.info(f"Removed intermediate file: {path}")
                except OSError as e:
                    logging.warning(f"Could not remove file {path}: {e}")
                    logging.warning(f"Could not remove directory {path}: {e}")
    
    # cleanup TE classification intermediate subdirectories
    if config.get('run_te_classification', False):
        classification_output_dir = config.get('te_classification_options', {}).get(
            'classification_output_dir_name', 'classification_results')
        classification_dir = os.path.join(config['output_dir'], classification_output_dir)
        
        te_matrices_dir = os.path.join(classification_dir, "TE_matrices")
        annotations_dir = os.path.join(classification_dir, "annotations")
        
        for subdir in [te_matrices_dir, annotations_dir]:
            if os.path.isdir(subdir):
                try:
                    shutil.rmtree(subdir)
                    logging.info(f"Removed TE classification intermediate directory: {subdir}")
                except OSError as e:
                    logging.warning(f"Could not remove directory {subdir}: {e}")

def main():
    parser = argparse.ArgumentParser(description="RNA-seq Analysis Pipeline Orchestrator")
    parser.add_argument("--config", required=True, help="Path to the YAML configuration file.")
    parser.add_argument("--samplesheet", required=True, help="Path to the CSV samplesheet file.")
    parser.add_argument("--output_dir", required=False, help="Override output directory from config file.")
    args = parser.parse_args()
    
    try:
        config, samples_data_list = setup_pipeline(args)

        if config.get('_has_fastq_input', True):
            prepare_star_index(config)
            prepare_sortmerna_index(config)
        else:
            logging.info("Skipping STAR and SortMeRNA preparation: all samples provide BAM input")
        prepare_bowtie2_index(config)
        bed_annotation_file, temp_bed_created = prepare_bed_annotation(config, samples_data_list)
        
        process_all_samples(samples_data_list, config, bed_annotation_file)
        
        merged_assembly_gtf = run_transcriptome_assembly(samples_data_list, config)
        merged_gene_counts, analysis_types = prepare_deseq2_counts(samples_data_list, config)
        run_te_analysis_pipeline(samples_data_list, config)
        classification_dir = run_te_classification(samples_data_list, config)
        if classification_dir and config.get('deseq2_options', {}).get('run_te_classification_step_deseq', False):
            run_single_te_classification_deseq2(classification_dir, config)
            te_classification.regenerate_te_summary_with_deseq2(classification_dir, config)
        
        run_unfiltered_te_deseq2(samples_data_list, config)
        run_main_deseq2(config, merged_gene_counts, analysis_types)
        run_final_reporting(samples_data_list, config)
        cleanup_temp_files(config, bed_annotation_file, temp_bed_created)
        cleanup_final_files(samples_data_list, config)
        
        logging.info("===== RNA-seq pipeline execution finished. =====")
        
    except utils.PipelineError as e:
        logging.error(f"Pipeline error: {e}")
        sys.exit(1)
    except Exception as e:
        logging.exception(f"Unexpected error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()