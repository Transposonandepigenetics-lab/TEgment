import os
import logging
import shutil
import pandas as pd
from .utils import PipelineError, check_file_exists


def validate_tool_path(tool_key, config, critical=True):
    tool_name = config.get('tool_paths', {}).get(tool_key, tool_key)
    
    if os.path.sep in tool_name:
        exists = os.path.exists(tool_name)
    else:
        exists = bool(shutil.which(tool_name))
    
    if not exists:
        msg = f"Tool '{tool_name}' ({'path' if os.path.sep in tool_name else 'command'}) not found"
        if critical:
            raise PipelineError(msg)
        logging.warning(f"{msg}. May cause issues if needed.")
        return False
    
    logging.debug(f"Tool '{tool_key}' accessible")
    return True


def _validate_required_config(config):
    required_fields = {
        'output_dir': str,
        'global_threads': (int, lambda x: x > 0),
        'global_memory_gb': ((int, float), lambda x: x > 0),
        'genome_fasta': str,
        'genome_annotation_gtf': str
    }
    
    for key, validator in required_fields.items():
        value = config.get(key)
        if value is None:
            raise PipelineError(f"Missing required config key: {key}")
        
        if isinstance(validator, tuple):
            types, condition = validator
            if not isinstance(value, types) or not condition(value):
                raise PipelineError(f"Invalid value for '{key}': {value}")
        
        if key in ('genome_fasta', 'genome_annotation_gtf'):
            check_file_exists(value, f"{key} file")


def _validate_rrna_removal(config, has_fastq_input=True):
    if not has_fastq_input:
        return

    if not config.get('run_rrna_removal'):
        return
    
    db_paths = config.get('sortmerna_db_path', [])
    if isinstance(db_paths, str):
        db_paths = [db_paths]
    if not db_paths:
        raise PipelineError("SortMeRNA enabled but no database paths specified")
    
    for db_path in db_paths:
        if not (os.path.exists(db_path) or os.path.exists(f"{db_path}.idx")):
            raise PipelineError(f"SortMeRNA database not found: {db_path}")
    
    validate_tool_path('sortmerna', config)


def _validate_alignment(config, has_fastq_input=True):
    if not config.get('run_alignment', True):
        return

    if not has_fastq_input:
        validate_tool_path('samtools', config)
        return
    
    validate_tool_path('star', config)
    validate_tool_path('samtools', config)
    
    for file_key in ('genome_fasta', 'genome_annotation_gtf'):
        file_path = config.get(file_key)
        if not file_path or not os.path.exists(file_path):
            raise PipelineError(f"{file_key} required for alignment but missing/invalid")


def _validate_preprocessing(config, has_fastq_input=True):
    if not has_fastq_input:
        return

    if config.get('fastp_options', {}).get('enable', True):
        validate_tool_path('fastp', config)
    
    if config.get('fastqc_report', True) or config.get('run_fastqc_processed', True):
        validate_tool_path('fastqc', config)


def _validate_umi_tools(config, has_fastq_input=True):
    if not has_fastq_input:
        return

    if not config.get('run_umi_tools_fastq_extract'):
        return
    
    validate_tool_path('umi_tools', config)
    umi_opts = config.get('umi_tools_fastq_extract_options', {})
    if not (umi_opts.get('bc_pattern') or umi_opts.get('extra_params')):
        logging.warning("UMI extraction enabled without bc_pattern or extra_params")


def _validate_deduplication(config):
    if not config.get('run_deduplication'):
        return
    
    method = config.get('deduplication_method')
    
    if method == 'umi_tools':
        validate_tool_path('umi_tools', config)
    elif method == 'picard_markduplicates':
        if not validate_tool_path('picard', config, critical=False):
            picard_jar = config.get('picard_options', {}).get('jar_path', 'picard.jar')
            if picard_jar != 'picard.jar' and not os.path.exists(picard_jar):
                raise PipelineError(f"Picard JAR not found: {picard_jar}")
            if picard_jar == 'picard.jar' and not shutil.which('java'):
                raise PipelineError("Java required for Picard but not found")


def _validate_strandness_check(config):
    if not config.get('check_strandness'):
        return
    
    script_path = config.get('tool_paths', {}).get('rseqc_infer_experiment_path', 'infer_experiment.py')
    if not (os.path.isfile(script_path) or shutil.which(script_path)):
        raise PipelineError(f"RSeQC script not found: {script_path}")
    
    if not (config.get('rseqc_bed_annotation') or config.get('genome_annotation_gtf')):
        raise PipelineError("Strandness check requires BED annotation or GTF file")


def _validate_te_analysis(config):
    if not config.get('run_te_analysis'):
        return
    
    if config.get('run_telocal'):
        te_gtf = config.get('telocal_te_locInd')
        if not te_gtf:
            raise PipelineError("TElocal enabled but telocal_te_locInd missing")
        check_file_exists(te_gtf, "TElocal TE GTF")
        
        tel_opts = config.get('telocal_options', {})
        telocal_mode = tel_opts.get('mode', 'multi')
        if not isinstance(telocal_mode, str):
            raise PipelineError(
                f"Invalid value for 'telocal_options.mode': {telocal_mode}. Expected 'multi' or 'uniq'."
            )
        telocal_mode = telocal_mode.strip().lower()
        if telocal_mode not in {'multi', 'uniq'}:
            raise PipelineError(
                f"Invalid value for 'telocal_options.mode': {telocal_mode}. Expected 'multi' or 'uniq'."
            )

        extra_params = tel_opts.get('extra_params', '')
        if extra_params and '--mode' in str(extra_params):
            raise PipelineError(
                "Do not set TElocal mode in telocal_options.extra_params. Use telocal_options.mode instead."
            )

        if tel_opts.get('use_singularity'):
            img = config.get('singularity_image_telocal') or tel_opts.get('singularity_image_telocal')
            if not img:
                raise PipelineError("TElocal Singularity image not specified")
            check_file_exists(img, "TElocal Singularity image")
        else:
            validate_tool_path('telocal', config)


def _validate_te_classification_options(config):
    if not config.get('run_te_classification', False):
        return

    te_class_opts = config.get('te_classification_options')
    if not isinstance(te_class_opts, dict):
        raise PipelineError("Missing required config section: te_classification_options")

    if not te_class_opts.get('enable', False):
        return

    if 'unknown_satellite_keywords' not in te_class_opts:
        raise PipelineError(
            "Missing required config key: te_classification_options.unknown_satellite_keywords"
        )

    keywords = te_class_opts.get('unknown_satellite_keywords')
    if not isinstance(keywords, list) or not keywords:
        raise PipelineError(
            "Invalid value for 'te_classification_options.unknown_satellite_keywords': expected a non-empty list of strings"
        )

    for kw in keywords:
        if not isinstance(kw, str) or not kw.strip():
            raise PipelineError(
                "Invalid value for 'te_classification_options.unknown_satellite_keywords': expected a non-empty list of strings"
            )


def _validate_deseq2_options(config):
    if not config.get('run_differential_expression', True):
        return

    deseq2_opts = config.get('deseq2_options', {})

    if 'lfc_threshold' not in deseq2_opts:
        raise PipelineError("Missing required config key: deseq2_options.lfc_threshold")

    lfc_threshold = deseq2_opts.get('lfc_threshold')
    if isinstance(lfc_threshold, bool) or not isinstance(lfc_threshold, (int, float)):
        raise PipelineError(
            f"Invalid value for 'deseq2_options.lfc_threshold': {lfc_threshold}. Expected a non-negative number."
        )
    if lfc_threshold < 0:
        raise PipelineError(
            f"Invalid value for 'deseq2_options.lfc_threshold': {lfc_threshold}. Must be >= 0."
        )

def validate_config(config, has_fastq_input=True):
    logging.info("Validating configuration")
    
    _validate_required_config(config)
    _validate_rrna_removal(config, has_fastq_input=has_fastq_input)
    _validate_alignment(config, has_fastq_input=has_fastq_input)
    _validate_preprocessing(config, has_fastq_input=has_fastq_input)
    _validate_umi_tools(config, has_fastq_input=has_fastq_input)
    _validate_deduplication(config)
    _validate_strandness_check(config)
    _validate_te_analysis(config)
    _validate_te_classification_options(config)
    
    if config.get('run_quantification', True):
        validate_tool_path('featureCounts', config)
    
    if config.get('run_differential_expression', True):
        _validate_deseq2_options(config)
        validate_tool_path('rscript', config)
    
    if config.get('run_bamcoverage'):
        validate_tool_path('bamCoverage', config)
    
    if config.get('run_multiqc', True):
        validate_tool_path('multiqc', config)
        mq_config = config.get('multiqc_options', {}).get('config_file')
        if mq_config:
            check_file_exists(mq_config, "MultiQC config file")
    
    logging.info("Configuration validation successful")
    return True


def validate_samplesheet(samplesheet_path, config):
    logging.info(f"Validating samplesheet: {samplesheet_path}")
    check_file_exists(samplesheet_path, "Samplesheet CSV")
    
    try:
        df = pd.read_csv(samplesheet_path)
    except Exception as e:
        raise PipelineError(f"Failed to read samplesheet: {e}")
    
    required_columns = {'sample_id', 'group', 'strandedness'}
    missing_cols = required_columns - set(df.columns)
    if missing_cols:
        raise PipelineError(f"Missing required columns: {', '.join(missing_cols)}")

    if 'fq1' not in df.columns:
        df['fq1'] = pd.NA
        logging.info("fq1 column missing, expecting BAM input via 'bam' column where needed")
    
    if 'fq2' not in df.columns:
        df['fq2'] = pd.NA
        logging.info("fq2 column missing, assuming single-end data")

    if 'bam' not in df.columns:
        df['bam'] = pd.NA
        logging.info("bam column missing, assuming FASTQ input")
    
    if 'replicate' not in df.columns:
        df['replicate'] = df.groupby('group').cumcount() + 1
        logging.info("Auto-generating replicate numbers within groups")
    
    valid_strandedness = {'none', 'forward', 'reverse', 'auto'}
    
    validated_rows = []
    for idx, row in df.iterrows():
        sample_id = str(row['sample_id']).strip() if pd.notna(row['sample_id']) else None
        if not sample_id:
            raise PipelineError(f"Empty sample_id at row {idx + 2}")

        bam_path = str(row['bam']).strip() if pd.notna(row['bam']) else None
        has_bam = bool(bam_path)
        
        fq1_path = str(row['fq1']).strip() if pd.notna(row['fq1']) else None
        has_fq1 = bool(fq1_path)

        if not has_bam and not has_fq1:
            raise PipelineError(f"Sample {sample_id} must provide either fq1 or bam")

        if has_bam:
            check_file_exists(bam_path, f"BAM for {sample_id}")
            row['bam'] = bam_path

        if (not has_bam) and (not os.path.exists(fq1_path)):
            output_dir = config.get('output_dir')
            trimmed_r1 = os.path.join(output_dir, sample_id, 'trimmed_reads_fastp', f'{sample_id}_trimmed_R1.fq.gz')
            aligned_bam = os.path.join(output_dir, sample_id, 'alignment_star', f'{sample_id}.Aligned.sortedByCoord.out.bam')
            
            if os.path.exists(trimmed_r1) or os.path.exists(aligned_bam):
                logging.warning(f"Raw FASTQ1 missing for {sample_id}, but found downstream processed files. Skipping input check to allow resume.")
            else:
                check_file_exists(fq1_path, f"FASTQ1 for {sample_id}")
        
        if (not has_bam) and pd.notna(row['fq2']) and str(row['fq2']).strip():
            fq2_path = str(row['fq2']).strip()
            if not os.path.exists(fq2_path):
                output_dir = config.get('output_dir')
                trimmed_r2 = os.path.join(output_dir, sample_id, 'trimmed_reads_fastp', f'{sample_id}_trimmed_R2.fq.gz')
                aligned_bam = os.path.join(output_dir, sample_id, 'alignment_star', f'{sample_id}.Aligned.sortedByCoord.out.bam')
                
                if os.path.exists(trimmed_r2) or os.path.exists(aligned_bam):
                    logging.warning(f"Raw FASTQ2 missing for {sample_id}, but found downstream processed files. Skipping input check to allow resume.")
                else:
                    check_file_exists(fq2_path, f"FASTQ2 for {sample_id}")
        
        strandedness = str(row['strandedness']).lower().strip()
        if strandedness not in valid_strandedness:
            raise PipelineError(f"Invalid strandedness '{row['strandedness']}' for {sample_id}")
        
        row['sample_id'] = sample_id
        if not has_bam:
            row['bam'] = pd.NA
        validated_rows.append(row)
    
    validated_df = pd.DataFrame(validated_rows)
    
    duplicate_ids = validated_df['sample_id'][validated_df['sample_id'].duplicated()].tolist()
    if duplicate_ids:
        raise PipelineError(f"Duplicate sample IDs found: {', '.join(duplicate_ids)}")
    
#    output_path = os.path.join(config['output_dir'], 'samplesheet_validated.csv')
#    os.makedirs(os.path.dirname(output_path), exist_ok=True)
#    validated_df.to_csv(output_path, index=False)
    
#    logging.info(f"Validated samplesheet saved to: {output_path}")
    return validated_df