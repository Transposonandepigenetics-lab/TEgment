import os
import logging
import pandas as pd
import json
import re
from .utils import (
    run_command, check_file_exists, get_tool_path, PipelineError,
    get_threads_for_tool, get_memory_for_tool
)


def run_multiqc(config, main_output_dir):
    if not config.get('run_multiqc', True):
        logging.info("Skipping MultiQC as per config")
        return None

    logging.info("Running MultiQC to aggregate results...")
    output_dir = os.path.join(main_output_dir, "multiqc_report")
    os.makedirs(output_dir, exist_ok=True)
    
    report_path = os.path.join(output_dir, "multiqc_report.html")
    if os.path.exists(report_path) and not config.get('overwrite', False):
        logging.info(f"MultiQC report exists: {report_path}. Skipping")
        return report_path

    multiqc_opts = config.get('multiqc_options', {})
    threads = get_threads_for_tool('multiqc', config, multiqc_opts)
    
    cmd = [
        get_tool_path("multiqc", config),
        main_output_dir,
        "-o", output_dir,
        "-f"
    ]
    
    if threads > 1:
        logging.info(f"MultiQC requested {threads} threads, but core aggregation is single-threaded")

    _add_multiqc_options(cmd, multiqc_opts)

    try:
        run_command(cmd, "MultiQC_aggregation", main_output_dir)
        check_file_exists(report_path, "MultiQC HTML report")
        logging.info(f"MultiQC report generated: {report_path}")
        return report_path
    except PipelineError as e:
        logging.error(f"MultiQC failed: {e}. Check if analysis directories exist and are populated")
        return None


def _add_multiqc_options(cmd, opts):
    option_map = {
        'title': '--title',
        'comment': '--comment',
        'config_file': '--config'
    }
    
    for key, flag in option_map.items():
        if value := opts.get(key):
            if key == 'config_file':
                check_file_exists(value, "MultiQC config file")
            cmd.extend([flag, value])
    
    if extra := opts.get('extra_params'):
        cmd.extend(extra.split())



def parse_sortmerna_log(log_file_path):
    if not os.path.exists(log_file_path):
        logging.warning(f"SortMeRNA log not found: {log_file_path}")
        return {}

    stats = {
        'rRNA_reads_count': 'N/A',
        'rRNA_reads_percent': 'N/A'
    }
    try:
        with open(log_file_path, 'r') as f:
            content = f.read()
            match = re.search(r"Total reads passing E-value threshold\s*=\s*(\d+)\s*\((\d+\.?\d*)\)", content)
            if match:
                stats['rRNA_reads_count'] = match.group(1)
                stats['rRNA_reads_percent'] = match.group(2)
            else:
                logging.warning(f"Could not parse rRNA stats from SortMeRNA log: {log_file_path}")
    except Exception as e:
        logging.error(f"Error parsing SortMeRNA log {log_file_path}: {e}")
    return stats

def create_pipeline_summary_report(samples_data, config, main_output_dir):
    """Generate comprehensive pipeline execution summary."""
    logging.info("Generating pipeline summary report...")
    summary_file = os.path.join(main_output_dir, "pipeline_summary.tsv")
    
    headers = [
        "Sample_ID",
        "Group",
        "Replicate",
        "Input_FQ1",
        "Input_FQ2",
        "Fastp_Reads_Before",
        "Fastp_Bases_Before",
        "Fastp_Reads_After",
        "Fastp_Bases_After",
        "Sortmerna_rRNA_Reads_Percent",
        "STAR_Uniquely_Mapped_Reads_Percent",
        "STAR_MultiMapped_Reads_Percent",
        "Inferred_Strandedness",
        "FeatureCounts_Assigned_Reads"
    ]
    
    summary_data = [_extract_sample_summary(sample, config, headers, main_output_dir) for sample in samples_data]
    
    try:
        df = pd.DataFrame(summary_data, columns=headers)
        df.to_csv(summary_file, sep='\t', index=False)
        logging.info(f"Pipeline summary saved: {summary_file}")
        return summary_file
    except Exception as e:
        logging.error(f"Failed to write pipeline summary: {e}")
        return None


def _extract_sample_summary(sample_info, config, headers, main_output_dir):
    row = {h: "N/A" for h in headers}
    
    sample_id = sample_info.get('sample_id')
    
    row['Sample_ID'] = sample_id or 'N/A'
    row['Group'] = sample_info.get('group', 'N/A')
    row['Replicate'] = sample_info.get('replicate', 'N/A')
    row['Input_FQ1'] = sample_info.get('fq1', 'N/A')
    row['Input_FQ2'] = sample_info.get('fq2', '')
    
    fastp_stats = sample_info.get('fastp_stats')
    if not fastp_stats and sample_id:
        json_path = sample_info.get('fastp_json_path')
        if not json_path:
            fastp_dir = os.path.join(main_output_dir, sample_id, "trimmed_reads_fastp")
            json_path = os.path.join(fastp_dir, f"{sample_id}.fastp.json")
        
        if json_path and os.path.exists(json_path):
            logging.debug(f"Loading fastp stats from disk for {sample_id}: {json_path}")
            fastp_stats = parse_fastp_json(json_path)
        else:
            logging.warning(f"Fastp JSON not found for {sample_id} at {json_path}")

    if fastp_stats:
        reads_before = fastp_stats.get('before_filtering_total_reads', 'N/A')
        bases_before = fastp_stats.get('before_filtering_total_bases', 'N/A')
        reads_after = fastp_stats.get('after_filtering_total_reads', 'N/A')
        bases_after = fastp_stats.get('after_filtering_total_bases', 'N/A')
        
        row['Fastp_Reads_Before'] = reads_before
        row['Fastp_Bases_Before'] = bases_before
        
        if reads_before != 'N/A' and reads_after != 'N/A':
            try:
                pct_reads = int(reads_after) * 100.0 / int(reads_before)
                row['Fastp_Reads_After'] = f"{reads_after} ({pct_reads:.0f}%)"
            except (ValueError, ZeroDivisionError):
                row['Fastp_Reads_After'] = reads_after
        else:
            row['Fastp_Reads_After'] = reads_after
        
        if bases_before != 'N/A' and bases_after != 'N/A':
            try:
                pct_bases = int(bases_after) * 100.0 / int(bases_before)
                row['Fastp_Bases_After'] = f"{bases_after} ({pct_bases:.0f}%)"
            except (ValueError, ZeroDivisionError):
                row['Fastp_Bases_After'] = bases_after
        else:
            row['Fastp_Bases_After'] = bases_after
    else:
        logging.warning(f"No fastp stats available for {sample_id}")

    if sample_id:
        sortmerna_log_path = sample_info.get('sortmerna_log_path') 
        if not sortmerna_log_path and config.get('output_dir'):
            base_output_for_sample = os.path.join(main_output_dir, sample_id)
            sortmerna_log_path = os.path.join(base_output_for_sample, "sortmerna_processed", f"{sample_id}_rRNA_aligned.log")

        if sortmerna_log_path and os.path.exists(sortmerna_log_path):
            sortmerna_stats = parse_sortmerna_log(sortmerna_log_path)
            rRNA_pct = sortmerna_stats.get('rRNA_reads_percent', 'N/A')
            if rRNA_pct != 'N/A':
                row['Sortmerna_rRNA_Reads_Percent'] = f"{rRNA_pct}%"
            else:
                row['Sortmerna_rRNA_Reads_Percent'] = rRNA_pct
        elif sortmerna_log_path:
            logging.debug(f"SortMeRNA log file not found at expected path for summary: {sortmerna_log_path}")
        else:
            logging.debug(f"Could not determine SortMeRNA log path for sample {sample_id}")

    star_stats = sample_info.get('star_log_stats')
    if not star_stats and sample_id:
        star_log_path = sample_info.get('star_log_path')
        if not star_log_path:
            alignment_dir = os.path.join(main_output_dir, sample_id, "alignment_star")
            star_log_path = os.path.join(alignment_dir, f"{sample_id}_Log.final.out")
        
        if star_log_path and os.path.exists(star_log_path):
            logging.debug(f"Loading STAR stats from disk for {sample_id}: {star_log_path}")
            star_stats = parse_star_log_final_out(star_log_path)
        else:
            logging.warning(f"STAR log not found for {sample_id} at {star_log_path}")

    if star_stats:
        row['STAR_Uniquely_Mapped_Reads_Percent'] = star_stats.get('uniquely_mapped_reads_percent', 'N/A')
        row['STAR_MultiMapped_Reads_Percent'] = star_stats.get('percent_of_reads_mapped_to_multiple_loci', 'N/A')
    else:
        logging.warning(f"No STAR stats available for {sample_id}")
    
    row['Inferred_Strandedness'] = sample_info.get('inferred_strandedness', 'N/A (or not auto)')
    row['FeatureCounts_Assigned_Reads'] = sample_info.get('featurecounts_assigned_reads', 'N/A')
    
    return row


def parse_star_log_final_out(log_file_path):
    if not os.path.exists(log_file_path):
        logging.warning(f"STAR Log.final.out not found: {log_file_path}")
        return {}
    
    stats = {}
    try:
        with open(log_file_path, 'r') as f:
            for line in f:
                if '|' not in line:
                    continue
                    
                key, val = line.split('|', 1)
                clean_key = (key.strip().lower()
                           .replace(" ", "_")
                           .replace("%", "percent")
                           .replace("(", "")
                           .replace(")", ""))
                stats[clean_key] = val.strip()
                
    except Exception as e:
        logging.error(f"Error parsing STAR log {log_file_path}: {e}")
    
    return stats


def parse_fastp_json(json_file_path):
    if not os.path.exists(json_file_path):
        logging.warning(f"fastp JSON not found: {json_file_path}")
        return {}
    
    stats = {}
    try:
        with open(json_file_path, 'r') as f:
            data = json.load(f)
        
        summary = data.get("summary", {})
        
        for stage in ["before_filtering", "after_filtering"]:
            if stage_data := summary.get(stage):
                for metric in ["total_reads", "total_bases", "q30_bases", "q30_rate"]:
                    if value := stage_data.get(metric):
                        stats[f"{stage}_{metric}"] = value
        
        if duplication := data.get("duplication"):
            stats["duplication_rate"] = duplication.get("rate")
            
    except Exception as e:
        logging.error(f"Error parsing fastp JSON {json_file_path}: {e}")
    
    return stats


def parse_featurecounts_summary(summary_file_path):
    if not os.path.exists(summary_file_path):
        logging.warning(f"featureCounts summary not found: {summary_file_path}")
        return None
    
    try:
        with open(summary_file_path, 'r') as f:
            for line in f:
                if line.startswith("Assigned"):
                    parts = line.strip().split('\t')
                    return parts[1] if len(parts) > 1 else None
    except Exception as e:
        logging.error(f"Error parsing featureCounts summary {summary_file_path}: {e}")
    
    return None