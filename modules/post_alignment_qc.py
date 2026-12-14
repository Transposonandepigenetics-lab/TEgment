import os
import logging
from .utils import (
    run_command, check_file_exists, get_tool_path, 
    PipelineError, get_threads_for_tool
)

def _index_bam_if_missing(bam_file, config):
    index_file = f"{bam_file}.bai"
    if os.path.exists(index_file):
        return

    logging.info(f"Indexing BAM file as index is missing: {bam_file}")
    samtools_path = get_tool_path("samtools", config)
    threads_opts = config.get('samtools_options', {}).get('index_options', {})
    threads = get_threads_for_tool('samtools_index', config, threads_opts)

    cmd = [
        samtools_path, "index",
        "-@", str(max(1, threads - 1)),
        bam_file
    ]

    run_command(cmd, f"samtools_index_{os.path.basename(bam_file)}", os.path.dirname(bam_file))
    check_file_exists(index_file, "BAM index file")

def run_deeptools_bamcoverage(sample_id, bam_file, config, bamcoverage_out_dir):
    if not config.get('run_bamcoverage', False):
        logging.info(f"Skipping bamCoverage for sample {sample_id}")
        return None

    logging.info(f"Running deepTools bamCoverage for sample: {sample_id}")
    os.makedirs(bamcoverage_out_dir, exist_ok=True)

    _index_bam_if_missing(bam_file, config)

    output_bw = os.path.abspath(os.path.join(bamcoverage_out_dir, f"{sample_id}.bw"))

    if os.path.exists(output_bw) and not config.get('overwrite', False):
        logging.info(f"bamCoverage output exists for {sample_id}. Skipping.")
        return output_bw

    cmd = _build_bamcoverage_command(bam_file, output_bw, config)

    try:
        run_cwd = os.path.dirname(os.path.abspath(bam_file))
        run_command(cmd, f"bamCoverage_{sample_id}", run_cwd)
        check_file_exists(output_bw, f"bamCoverage output for {sample_id}")

        logging.info(f"bamCoverage completed for {sample_id}")
        return output_bw

    except PipelineError as e:
        logging.error(f"bamCoverage failed for {sample_id}: {e}")
        return None


def _build_bamcoverage_command(bam_file, output_bw, config):
    bc_opts = config.get('bamcoverage_options', {})
    bamcoverage_path = get_tool_path("bamCoverage", config)
    threads = get_threads_for_tool('bamCoverage', config, bc_opts)
    
    cmd = [
        bamcoverage_path,
        "-b", os.path.abspath(bam_file),
        "-o", output_bw,
        "--numberOfProcessors", str(threads),
        "--normalizeUsing", bc_opts.get("normalize_using", "RPKM")
    ]
    
    for param, flag in [
        ("bin_size", "--binSize"),
        ("smooth_length", "--smoothLength")
    ]:
        value = bc_opts.get(param)
        if value:
            cmd.extend([flag, str(value)])
    
    extra_params = bc_opts.get('extra_params')
    if extra_params:
        cmd.extend(extra_params.split())
    
    return cmd