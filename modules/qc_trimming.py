import os
import logging
import shutil
import pandas as pd
from .utils import run_command, check_file_exists, get_tool_path, PipelineError, get_threads_for_tool


def run_fastqc_on_sample(sample_id, fastq_files, config, fastqc_out_dir, step_suffix=""):
    valid_files = [f for f in (fastq_files or []) if f and os.path.exists(f)]
    if not valid_files:
        logging.info(f"No valid FASTQ files for FastQC{step_suffix} for sample {sample_id}. Skipping.")
        return

    logging.info(f"Running FastQC{step_suffix} for sample: {sample_id} on files: {', '.join(valid_files)}")
    os.makedirs(fastqc_out_dir, exist_ok=True)

    expected_outputs = []
    for fq in valid_files:
        base = os.path.basename(fq)
        for ext in ['.fastq.gz', '.fq.gz', '.fastq', '.fq']:
            if base.endswith(ext):
                base = base[:-len(ext)]
                break
        expected_outputs.extend([
            os.path.join(fastqc_out_dir, f"{base}_fastqc.html"),
            os.path.join(fastqc_out_dir, f"{base}_fastqc.zip")
        ])

    if all(os.path.exists(f) for f in expected_outputs) and not config.get('overwrite', False):
        logging.info(f"FastQC{step_suffix} output already exists for sample {sample_id}. Skipping.")
        return

    threads = get_threads_for_tool('fastqc', config, config.get('fastqc_options', {}))
    cmd = [get_tool_path("fastqc", config), "-o", fastqc_out_dir, "-t", str(threads)] + valid_files
    
    run_command(cmd, f"FastQC{step_suffix}_{sample_id}", fastqc_out_dir)
    
    for f in expected_outputs:
        check_file_exists(f, f"FastQC output for {sample_id} ({os.path.basename(f)})")

    logging.info(f"FastQC{step_suffix} completed for sample: {sample_id}")


def run_fastp(sample_id, fq1_in, fq2_in, config, trimmed_reads_dir):
    logging.info(f"Running fastp trimming for sample: {sample_id}")
    os.makedirs(trimmed_reads_dir, exist_ok=True)

    fastp_opts = config.get('fastp_options', {})
    threads = get_threads_for_tool('fastp', config, fastp_opts)
    
    output_fq1 = os.path.join(trimmed_reads_dir, f"{sample_id}_trimmed_R1.fq.gz")
    output_fq2 = os.path.join(trimmed_reads_dir, f"{sample_id}_trimmed_R2.fq.gz") if pd.notna(fq2_in) and fq2_in else None
    html_report = os.path.join(trimmed_reads_dir, f"{sample_id}.fastp.html")
    json_report = os.path.join(trimmed_reads_dir, f"{sample_id}.fastp.json")

    expected_outputs = [output_fq1, html_report, json_report]
    if output_fq2:
        expected_outputs.append(output_fq2)
    
    if all(os.path.exists(f) for f in expected_outputs) and not config.get('overwrite', False):
        logging.info(f"fastp output already exists for sample {sample_id}. Skipping.")
        return output_fq1, output_fq2, json_report

    cmd = [
        get_tool_path("fastp", config),
        "-i", fq1_in, "-o", output_fq1,
        "--html", html_report, "--json", json_report,
        "--thread", str(threads),
        "--length_required", str(fastp_opts.get('length_required', 20)),
        "--average_qual", str(fastp_opts.get('average_qual', 20))
    ]

    if output_fq2:
        cmd.extend(["-I", fq2_in, "-O", output_fq2])
        if fastp_opts.get('detect_adapter_for_pe', True):
            cmd.append("--detect_adapter_for_pe")
            
    if fastp_opts.get('enable_correction', False):
        cmd.append("--correction") 
    
    if fastp_opts.get('extra_params'):
        cmd.extend(fastp_opts['extra_params'].split())

    run_command(cmd, f"fastp_{sample_id}", trimmed_reads_dir)
    
    for f in expected_outputs:
        check_file_exists(f, f"fastp output for {sample_id} ({os.path.basename(f)})")

    logging.info(f"fastp trimming completed for sample: {sample_id}")
    return output_fq1, output_fq2, json_report


def run_sortmerna(sample_id, fq1_in, fq2_in, config, sortmerna_out_dir):
    logging.info(f"Running SortMeRNA for rRNA removal for sample: {sample_id}")
    os.makedirs(sortmerna_out_dir, exist_ok=True)

    sortmerna_opts = config.get('sortmerna_options', {})
    threads = get_threads_for_tool('sortmerna', config, sortmerna_opts)

    shared_index_dir = config.get('sortmerna_index_path')
    if not shared_index_dir or not os.path.isdir(os.path.join(shared_index_dir, 'idx')):
        raise PipelineError("SortMeRNA index not found. Check 'sortmerna_index_path' in config or ensure index preparation ran.")

    sample_work_dir = os.path.join(sortmerna_out_dir, "temp_workdir")
    if os.path.exists(sample_work_dir):
        shutil.rmtree(sample_work_dir)
    os.makedirs(sample_work_dir)

    aligned_prefix = os.path.abspath(os.path.join(sortmerna_out_dir, f"{sample_id}_rRNA_aligned"))
    non_rrna_prefix = os.path.abspath(os.path.join(sortmerna_out_dir, f"{sample_id}_non_rRNA"))
    
    non_rrna_fq1_final = f"{non_rrna_prefix}_fwd.fq.gz" if fq2_in else f"{non_rrna_prefix}.fq.gz"
    non_rrna_fq2_final = f"{non_rrna_prefix}_rev.fq.gz" if fq2_in else None

    expected_outputs = [non_rrna_fq1_final]
    if non_rrna_fq2_final:
        expected_outputs.append(non_rrna_fq2_final)

    if all(os.path.exists(f) for f in expected_outputs) and not config.get('overwrite', False):
        logging.info(f"SortMeRNA output already exists for {sample_id}. Skipping.")
        return non_rrna_fq1_final, non_rrna_fq2_final

    cmd = [
        get_tool_path("sortmerna", config),
        "--idx-dir", os.path.join(shared_index_dir, 'idx'),
        "--kvdb", os.path.join(sample_work_dir, 'kvdb'),
        "--readb", os.path.join(sample_work_dir, 'readb'),
        "--threads", str(threads)
    ]
    
    if sortmerna_opts.get('use_no_best', True):
        cmd.extend(["--no-best", "--num_alignments", "1"])
    
    db_paths = config.get('sortmerna_db_path', [])
    if isinstance(db_paths, str):
        db_paths = [db_paths]
    for db_path in db_paths:
        cmd.extend(["--ref", db_path])
    
    cmd.extend(["--reads", fq1_in])
    if fq2_in:
        cmd.extend(["--reads", fq2_in, "--paired_out", "--out2"])
    
    cmd.extend(["--aligned", aligned_prefix, "--other", non_rrna_prefix, "--fastx"])
    
    if sortmerna_opts.get('extra_params'):
        cmd.extend(sortmerna_opts['extra_params'].split())
    
    run_command(cmd, f"SortMeRNA_{sample_id}", sample_work_dir)

    for f in expected_outputs:
        check_file_exists(f, f"Final SortMeRNA output for {sample_id} ({os.path.basename(f)})")
    
    if os.path.exists(sample_work_dir):
        try:
            shutil.rmtree(sample_work_dir)
            logging.info(f"Removed SortMeRNA temporary work directory: {sample_work_dir}")
        except Exception as e:
            logging.warning(f"Could not remove SortMeRNA work directory {sample_work_dir}: {e}")

    logging.info(f"SortMeRNA completed for sample: {sample_id}")
    return non_rrna_fq1_final, non_rrna_fq2_final


def run_umi_tools_fastq_extract(sample_id, fq1_in, fq2_in, config, umi_extract_out_dir):
    logging.info(f"Running umi_tools extract for sample: {sample_id}")
    os.makedirs(umi_extract_out_dir, exist_ok=True)

    umi_opts = config.get('umi_tools_fastq_extract_options', {})
    
    output_fq1 = os.path.join(umi_extract_out_dir, f"{sample_id}_umi_extracted_R1.fq.gz")
    output_fq2 = os.path.join(umi_extract_out_dir, f"{sample_id}_umi_extracted_R2.fq.gz") if fq2_in else None
    log_file = os.path.join(umi_extract_out_dir, f"{sample_id}{umi_opts.get('log_file_suffix', '_umi_extract.log')}")

    expected_outputs = [output_fq1, log_file]
    if output_fq2:
        expected_outputs.append(output_fq2)

    if all(os.path.exists(f) for f in expected_outputs) and not config.get('overwrite', False):
        logging.info(f"umi_tools extract output already exists for {sample_id}. Skipping.")
        return output_fq1, output_fq2
    
    cmd = [
        get_tool_path("umi_tools", config), "extract",
        "--stdin", fq1_in, "--stdout", output_fq1, "--log", log_file
    ]

    if umi_opts.get('bc_pattern'):
        cmd.extend(["--bc-pattern", umi_opts['bc_pattern']])
    
    if fq2_in:
        cmd.extend(["--read2-in", fq2_in, "--read2-out", output_fq2])
        if umi_opts.get('bc_pattern2'):
            cmd.extend(["--bc-pattern2", umi_opts['bc_pattern2']])
    
    if umi_opts.get('discard_read', False):
        cmd.append("--discard-read")

    if umi_opts.get('extra_params'):
        cmd.extend(umi_opts['extra_params'].split())
    
    run_command(cmd, f"umi_tools_extract_{sample_id}", umi_extract_out_dir)
    
    for f in expected_outputs:
        check_file_exists(f, f"umi_tools extract output for {sample_id} ({os.path.basename(f)})")

    logging.info(f"umi_tools extract completed for sample: {sample_id}")
    return output_fq1, output_fq2


def process_sample_qc_trimming(sample, config, sample_out_dir):
    sample_id = sample['sample_id']
    fq1_current = sample['fq1']
    fq2_current = sample.get('fq2')
    fastp_json_report = None

    if config.get('fastqc_report', False):
        raw_files = [fq1_current] + ([fq2_current] if fq2_current and pd.notna(fq2_current) else [])
        run_fastqc_on_sample(sample_id, raw_files, config, 
                           os.path.join(sample_out_dir, "fastqc_raw_report"), "_raw_report")

    if config.get('fastp_options', {}).get('enable', False):
        fq1_current, fq2_current, fastp_json_report = run_fastp(
            sample_id, fq1_current, fq2_current, config, 
            os.path.join(sample_out_dir, "trimmed_reads_fastp"))
    else:
        logging.info(f"Trimming via fastp skipped for {sample_id} as it's not enabled in fastp_options.")

    if config.get('run_umi_tools_fastq_extract', False):
        fq1_current, fq2_current = run_umi_tools_fastq_extract(
            sample_id, fq1_current, fq2_current, config,
            os.path.join(sample_out_dir, "umi_extracted_reads"))
    else:
        logging.info(f"umi_tools extract on FASTQs skipped for {sample_id}.")

    if config.get('run_rrna_removal', False):
        fq1_current, fq2_current = run_sortmerna(
            sample_id, fq1_current, fq2_current, config,
            os.path.join(sample_out_dir, "sortmerna_processed"))
    else:
        logging.info(f"SortMeRNA skipped for {sample_id} (not enabled in config).")

    if config.get('run_fastqc_processed', True):
        processed_files = [fq1_current] + ([fq2_current] if fq2_current and pd.notna(fq2_current) else [])
        run_fastqc_on_sample(sample_id, processed_files, config,
                           os.path.join(sample_out_dir, "fastqc_processed"), "_processed")

    return fq1_current, fq2_current, fastp_json_report