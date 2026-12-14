import os
import logging
import subprocess
from .utils import (
    run_command, check_file_exists, get_tool_path, 
    PipelineError, build_singularity_cmd, get_threads_for_tool
)


def is_bam_paired_end(bam_file, config):
    samtools_path = get_tool_path("samtools", config)
    threads_config = config.get('samtools_options', {}).get('view_options', {})
    threads = get_threads_for_tool('samtools_view_pairing_check', config, threads_config)
    samtools_threads_param = str(max(0, threads - 1))

    cmd = [samtools_path, "view", "-@", samtools_threads_param, "-c", "-f", "1", bam_file]
    
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, check=True)
        return int(result.stdout.strip()) > 0
    except (subprocess.CalledProcessError, ValueError) as e:
        error_msg = getattr(e, 'stderr', str(e))
        logging.error(f"Failed to check BAM pairing for {bam_file}: {error_msg}")
        raise PipelineError(f"samtools view failed for {bam_file}")


def _get_strand_param(resolved_strandedness):
    strand_map = {"forward": "forward", "reverse": "reverse"}
    return strand_map.get(resolved_strandedness, "no")


def _get_telocal_mode(config):
    mode = config.get('telocal_options', {}).get('mode', 'multi')
    if not isinstance(mode, str):
        raise PipelineError(f"Invalid TElocal mode: {mode}. Expected 'multi' or 'uniq'.")

    normalized_mode = mode.strip().lower()
    if normalized_mode not in {"multi", "uniq"}:
        raise PipelineError(f"Invalid TElocal mode: {mode}. Expected 'multi' or 'uniq'.")

    return normalized_mode


def _build_telocal_command(sample, bam_path, config, output_prefix, telocal_mode):
    base_cmd = [
        "TElocal",
        "--BAM", bam_path,
        "--GTF", config['genome_annotation_gtf'],
        "--TE", config['telocal_te_locInd'],
        "--project", output_prefix,
        "--stranded", _get_strand_param(sample.get('resolved_strandedness', 'none')),
        "--mode", telocal_mode,
        "--sortByPos"
    ]

    if not is_bam_paired_end(bam_path, config):
        telocal_opts = config.get('telocal_options', {})
        frag_len = telocal_opts.get("fragment_length_se_telocal")
        if frag_len:
            base_cmd.extend(["--read_length", str(frag_len)])
        else:
            logging.warning(f"SE data for {sample['sample_id']}: fragment_length_se_telocal not set")

    extra_params = config.get('telocal_options', {}).get('extra_params', '')
    if extra_params:
        base_cmd.extend(extra_params.split())

    return base_cmd


def _prepare_singularity_command(base_cmd, config, bind_paths, image_key, tool_name):
    telocal_opts = config.get('telocal_options', {})
    if not telocal_opts.get('use_singularity', False):
        tool_exe = get_tool_path(tool_name, config)
        return [tool_exe] + base_cmd[1:]

    singularity_image = config.get(image_key) or telocal_opts.get(image_key)
    if not singularity_image:
        raise PipelineError(f"{tool_name} Singularity enabled but {image_key} not provided")
    
    check_file_exists(singularity_image, f"{tool_name} Singularity image")
    
    processed_paths = []
    for path in bind_paths:
        processed_paths.append(os.path.dirname(path) if os.path.isfile(path) else path)
    
    return build_singularity_cmd(singularity_image, list(set(processed_paths)), config) + base_cmd


def run_telocal_for_sample(sample, final_bam_path, config, te_local_out_dir):
    sample_id = sample['sample_id']
    telocal_mode = _get_telocal_mode(config)
    logging.info(f"Running TElocal for sample: {sample_id} (mode: {telocal_mode})")
    
    os.makedirs(te_local_out_dir, exist_ok=True)
    mode_suffix = "" if telocal_mode == "multi" else f"_{telocal_mode}"
    output_prefix = os.path.join(te_local_out_dir, f"{sample_id}_telocal{mode_suffix}")
    output_cnt_table = f"{output_prefix}.cntTable"

    if os.path.exists(output_cnt_table) and not config.get('overwrite', False):
        logging.info(f"TElocal output exists for {sample_id} (mode: {telocal_mode}). Skipping.")
        return output_cnt_table

    base_cmd = _build_telocal_command(sample, final_bam_path, config, output_prefix, telocal_mode)
    bind_paths = [final_bam_path, config['genome_annotation_gtf'], config['telocal_te_locInd'], te_local_out_dir]
    
    cmd = _prepare_singularity_command(base_cmd, config, bind_paths, 
                                     'singularity_image_telocal', 'TElocal')

    run_command(cmd, f"TElocal_{sample_id}_{telocal_mode}", te_local_out_dir)
    check_file_exists(output_cnt_table, f"TElocal cntTable for {sample_id}")
    
    logging.info(f"TElocal completed for {sample_id}: {output_cnt_table}")
    return output_cnt_table


def _segregate_bams_by_group(samples_data, config):
    deseq2_opts = config.get('deseq2_options', {})
    control_group = deseq2_opts.get('control_group', 'control').lower()
    treatment_group = deseq2_opts.get('treatment_group', 'treatment').lower()
    
    control_bams, treatment_bams, all_bams = [], [], []
    
    for sample in samples_data:
        bam_path = sample.get('final_bam_path')
        if not bam_path:
            raise PipelineError(f"Final BAM path missing for sample {sample['sample_id']}")
        
        check_file_exists(bam_path, f"BAM for sample {sample['sample_id']}")
        all_bams.append(bam_path)
        
        group = sample.get('group', 'unknown_group').lower()
        if group == control_group:
            control_bams.append(bam_path)
        elif group == treatment_group:
            treatment_bams.append(bam_path)
        else:
            logging.warning(f"Sample {sample['sample_id']} group '{group}' doesn't match control/treatment")

    return control_bams, treatment_bams, all_bams


def _run_telocal_analysis(samples_data, config, main_output_dir):
    if not config.get('run_telocal', False):
        logging.info("Skipping TElocal: run_telocal = false")
        return {}

    logging.info("Starting TElocal processing...")
    telocal_results = {}
    
    for sample in samples_data:
        sample_id = sample['sample_id']
        
        if not sample.get('final_bam_path'):
            logging.error(f"Missing final_bam_path for {sample_id}. Skipping TElocal.")
            continue
            
        if 'resolved_strandedness' not in sample:
            logging.error(f"Missing resolved_strandedness for {sample_id}. Skipping TElocal.")
            continue

        sample_output_dir = os.path.join(main_output_dir, sample_id, "te_local")
        
        try:
            cnt_table_path = run_telocal_for_sample(sample, sample['final_bam_path'], 
                                                   config, sample_output_dir)
            telocal_results[sample_id] = cnt_table_path
        except Exception as e:
            logging.error(f"TElocal failed for {sample_id}: {e}")
    
    return telocal_results


def process_te_analysis(samples_data, config, main_output_dir):
    if not config.get('run_te_analysis', False):
        logging.info("Skipping TE analysis: run_te_analysis = false")
        return {}

    telocal_results = _run_telocal_analysis(samples_data, config, main_output_dir)
    return telocal_results