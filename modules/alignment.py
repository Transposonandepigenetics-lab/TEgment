import os
import logging
import shutil
from .utils import (
    run_command,
    check_file_exists,
    get_tool_path,
    PipelineError,
    get_threads_for_tool,
    get_memory_for_tool,
)


def generate_star_index(config):
    logging.info("Checking STAR index")
    
    star = get_tool_path("STAR", config)
    genome_dir = config.get("star_genome_dir") or os.path.join(config['output_dir'], "star_index")
    
    if not config.get("star_genome_dir"):
        config["star_genome_dir"] = genome_dir
        logging.warning(f"STAR genome directory defaulted to: {genome_dir}")

    opts = config.get("star_options", {})
    threads = get_threads_for_tool("star_index_threads", config, opts)
    
    sa_file = os.path.join(genome_dir, "SA")
    params_file = os.path.join(genome_dir, "genomeParameters.txt")
    
    index_exists = all(os.path.exists(f) for f in [sa_file, params_file])
    should_overwrite = config.get("overwrite_star_index", False) or config.get("overwrite", False)
    
    if index_exists and not should_overwrite:
        logging.info(f"Using existing STAR index at {genome_dir}")
        check_file_exists(params_file, "STAR genomeParameters.txt")
        return
    
    if index_exists:
        logging.info(f"Regenerating STAR index at {genome_dir}")
    else:
        logging.info(f"Generating STAR index at {genome_dir}")
    
    os.makedirs(genome_dir, exist_ok=True)
    
    cmd = [
        star, "--runMode", "genomeGenerate",
        "--genomeDir", genome_dir,
        "--genomeFastaFiles", config["genome_fasta"],
        "--sjdbGTFfile", config["genome_annotation_gtf"],
        "--runThreadN", str(threads),
    ]
    
    ram_bytes = get_memory_for_tool("star_genome_generate_ram", config, opts, "limitGenomeGenerateRAM_gb")
    if ram_bytes:
        cmd.extend(["--limitGenomeGenerateRAM", str(ram_bytes)])
    
    run_cwd = genome_dir
    os.makedirs(run_cwd, exist_ok=True)
    
    try:
        run_command(cmd, "STAR_genome_generate", run_cwd)
    except PipelineError as e:
        logging.error(f"STAR index generation failed: {e}")
        if os.path.exists(genome_dir):
            logging.info(f"Cleaning up incomplete index: {genome_dir}")
            try:
                shutil.rmtree(genome_dir)
            except OSError as rm_e:
                logging.error(f"Failed to remove {genome_dir}: {rm_e}")
        raise
    
    check_file_exists(sa_file, "STAR SA file")
    check_file_exists(params_file, "STAR genomeParameters.txt")
    logging.info(f"STAR index ready at {genome_dir}")


def run_star_alignment(sample_id, fq1, fq2, config, out_dir, fastp_json=None):
    logging.info(f"Aligning {sample_id}")
    
    os.makedirs(out_dir, exist_ok=True)
    star = get_tool_path("STAR", config)
    opts = config.get("star_options", {})
    threads = get_threads_for_tool("star", config, opts)
    
    prefix = os.path.join(out_dir, f"{sample_id}_")
    bam = os.path.join(out_dir, f"{sample_id}_Aligned.sortedByCoord.out.bam")
    log = os.path.join(out_dir, f"{sample_id}_Log.final.out")
    bai = f"{bam}.bai"
    
    if all(os.path.exists(f) for f in [bam, log, bai]) and not config.get("overwrite", False):
        return bam, log
    
    reads = [fq1] + ([fq2] if fq2 else [])
    
    cmd = [
        star,
        "--genomeDir", config["star_genome_dir"],
        "--readFilesIn", *reads,
        "--readFilesCommand", "zcat",
        "--outFileNamePrefix", prefix,
        "--runThreadN", str(threads),
        "--sjdbGTFfile", config["genome_annotation_gtf"],
        "--twopassMode", opts.get("twopass_mode", "Basic"),
        "--outFilterType", opts.get("out_filter_type", "BySJout"),
        "--outSAMattributes", *opts.get("out_sam_attributes", ["NH","HI","AS","nM","NM","MD","jM","jI","XS"]),
        "--winAnchorMultimapNmax", str(opts.get("win_anchor_multimap_nmax", 200)),
        "--outFilterMultimapNmax", str(opts.get("out_filter_multimap_nmax", 100)),
        "--outSAMtype", *opts.get("out_sam_type", "BAM SortedByCoordinate").split(),
    ]
    
    if strand_field := opts.get("out_sam_strand_field"):
        cmd.extend(["--outSAMstrandField", strand_field])
    
    if ram_sort := get_memory_for_tool("star_bam_sort_ram", config, opts, "limitBAMsortRAM_gb"):
        cmd.extend(["--limitBAMsortRAM", str(ram_sort)])
    
    if extra := opts.get("extra_params"):
        cmd.extend(extra.split())
    
    run_command(cmd, f"STAR_align_{sample_id}", out_dir)
    
    for filepath, desc in [(bam, "BAM"), (log, "Log")]:
        check_file_exists(filepath, f"{desc} for {sample_id}")
    
    if not os.path.exists(bai) or config.get("overwrite", False):
        samtools = get_tool_path("samtools", config)
        idx_cmd = [samtools, "index", "-@", str(max(1, threads - 1)), bam]
        run_command(idx_cmd, f"samtools_index_{sample_id}", out_dir)
    
    check_file_exists(bai, f"BAM index for {sample_id}")
    logging.info(f"Alignment complete: {sample_id}")
    
    return bam, log


def run_eastr_filtering(sample_id, input_bam, config, out_dir):
    eastr_opts = config.get('eastr_options', {})
    
    if not eastr_opts.get('enable', False):
        logging.info(f"EASTR disabled for {sample_id}, using input BAM")
        return input_bam
    
    logging.info(f"Running EASTR filtering for {sample_id}")
    os.makedirs(out_dir, exist_ok=True)
    
    output_bam = os.path.join(out_dir, f"{sample_id}_EASTR_filtered.bam")
    output_bai = f"{output_bam}.bai"
    
    if os.path.exists(output_bam) and os.path.exists(output_bai) and not config.get('overwrite', False):
        logging.info(f"EASTR output exists for {sample_id}. Skipping")
        return output_bam
    
    bowtie2_index = _get_bowtie2_index(eastr_opts, config)
    reference_fasta = eastr_opts.get('reference_fasta') or config['genome_fasta']
    
    sample_work_dir = os.path.join(out_dir, sample_id)
    os.makedirs(sample_work_dir, exist_ok=True)
    
    temp_output = os.path.join(sample_work_dir, f"{os.path.basename(input_bam).replace('.bam', '')}_EASTR_filtered.bam")
    
    cmd = [
        get_tool_path("eastr", config),
        "--bam", input_bam,
        "--reference", reference_fasta,
        "--bowtie2_index", bowtie2_index,
        "--out_filtered_bam", sample_work_dir,
        "--removed_alignments_bam"
    ]
    
    threads = get_threads_for_tool('eastr', config, eastr_opts)
    if threads:
        cmd.extend(["-p", str(threads)])
    
    if extra := eastr_opts.get('extra_params'):
        cmd.extend(extra.split())
    
    run_command(cmd, f"EASTR_{sample_id}", out_dir)
    
    check_file_exists(temp_output, f"EASTR temp output for {sample_id}")
    
    if os.path.exists(output_bam):
        os.remove(output_bam)
        if os.path.exists(output_bai):
            os.remove(output_bai)
    
    shutil.move(temp_output, output_bam)
    
    temp_index = f"{temp_output}.bai"
    if os.path.exists(temp_index):
        shutil.move(temp_index, output_bai)
    else:
        samtools = get_tool_path("samtools", config)
        idx_cmd = [samtools, "index", output_bam]
        run_command(idx_cmd, f"Samtools_Index_EASTR_{sample_id}", out_dir)
    
    check_file_exists(output_bam, f"EASTR filtered BAM for {sample_id}")
    check_file_exists(output_bai, f"EASTR BAM index for {sample_id}")
    
    logging.info(f"EASTR filtering complete: {sample_id}")
    return output_bam


def _get_bowtie2_index(eastr_opts, config):
    index_prefix = config.get('bowtie2_index_prefix') or eastr_opts.get('bowtie2_index_prefix') or eastr_opts.get('_internal_bowtie2_index_prefix')
    if not index_prefix:
        raise PipelineError("Bowtie2 index for EASTR not found in config")
    check_file_exists(f"{index_prefix}.1.bt2", "Bowtie2 index for EASTR")
    return index_prefix