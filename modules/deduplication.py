import os
import logging
import shutil
from pathlib import Path
from .utils import run_command, check_file_exists, get_tool_path, PipelineError, get_threads_for_tool


class DeduplicationHandler:
    def __init__(self, config):
        self.config = config
        self.overwrite = config.get('overwrite', False)
    
    def _get_tool_command(self, tool_name, jar_path=None, memory_gb=None):
        if jar_path and os.path.exists(jar_path):
            java_mem = f"-Xmx{int(memory_gb or 4)}g"
            return ["java", java_mem, "-jar", jar_path]
        
        cmd_path = get_tool_path(tool_name, self.config)
        if not shutil.which(cmd_path):
            raise PipelineError(f"Tool '{tool_name}' not found in PATH")
        return [cmd_path]
    
    def _output_exists(self, paths):
        return not self.overwrite and all(os.path.exists(p) for p in paths)

    def _run_umi_tools_dedup(self, sample_id, input_bam, output_dir, is_paired):
        output_bam = output_dir / f"{sample_id}_umi_dedup.bam"
        log_file = output_dir / f"{sample_id}_umi_tools_dedup.log"
        
        if self._output_exists([output_bam]):
            logging.info(f"UMI-tools output BAM exists for {sample_id}, skipping")
            return output_bam
        
        umi_opts = self.config.get('umi_tools_options', {})
        cmd = [
            get_tool_path("umi_tools", self.config), "dedup",
            "-I", str(input_bam),
            "-S", str(output_bam),
            "--log", str(log_file),
            "--method", umi_opts.get('method', 'directional')
        ]
        
        if is_paired:
            cmd.append("--paired")
        
        if extra_params := umi_opts.get('extra_params'):
            cmd.extend(extra_params.split())
        
        run_command(cmd, f"UMI_tools_dedup_{sample_id}", output_dir)
        
        check_file_exists(output_bam, f"UMI-tools BAM for {sample_id}")
        
        self._index_bam(output_bam, sample_id, "umi_dedup")
        return output_bam
    
    def _run_picard_markdup(self, sample_id, input_bam, output_dir):
        output_bam = output_dir / f"{sample_id}_markdup.bam"
        metrics_file = output_dir / f"{sample_id}_markdup_metrics.txt"
        index_file = Path(str(output_bam) + ".bai")
        
        if self._output_exists([output_bam, metrics_file, index_file]):
            logging.info(f"Picard output exists for {sample_id}, skipping")
            return output_bam
        
        picard_opts = self.config.get('picard_options', {})
        memory_gb = picard_opts.get('memory_gb', self.config.get('global_memory_gb', 4))
        
        try:
            cmd = self._get_tool_command('picard', 
                                       picard_opts.get('jar_path'), 
                                       memory_gb)
            cmd.append("MarkDuplicates")
        except PipelineError:
            jar_path = picard_opts.get('jar_path', 'picard.jar')
            cmd = self._get_tool_command(None, jar_path, memory_gb)
            cmd.append("MarkDuplicates")
        
        cmd.extend([
            f"INPUT={input_bam}",
            f"OUTPUT={output_bam}",
            f"METRICS_FILE={metrics_file}",
            "CREATE_INDEX=true",
            "VALIDATION_STRINGENCY=SILENT",
            "REMOVE_DUPLICATES=false"
        ])
        
        if extra_params := picard_opts.get('extra_params'):
            for param in extra_params.split():
                cmd.append(f"{param}=true" if "=" not in param else param)
        
        run_command(cmd, f"Picard_MarkDuplicates_{sample_id}", output_dir)
        
        for path, desc in [(output_bam, "BAM"), (metrics_file, "metrics"), (index_file, "index")]:
            check_file_exists(path, f"Picard {desc} for {sample_id}")
        
        return output_bam
    
    def _index_bam(self, bam_path, sample_id, suffix):
        threads_config_key = f'samtools_index_{suffix}'
        num_threads = self.config.get('global_threads', 1)
        samtools_cmd = [
            get_tool_path("samtools", self.config), 
            "index", 
        ]
        if int(num_threads) > 1:
            samtools_cmd.extend(["-@", str(max(1, int(num_threads) - 1))])

        samtools_cmd.append(str(bam_path))

        run_command(samtools_cmd, f"samtools_index_{suffix}_{sample_id}", bam_path.parent)
        check_file_exists(str(bam_path) + ".bai", f"BAM index for {sample_id} ({suffix})")
    
    def process(self, sample_id, input_bam, sample_out_dir, is_paired=False):
        if not self.config.get('run_deduplication', False):
            logging.info(f"Deduplication disabled for {sample_id}")
            return input_bam
        
        method = self.config.get('deduplication_method', 'none')
        if method == 'none':
            logging.info(f"Deduplication method 'none' for {sample_id}")
            return input_bam
        
        output_dir = Path(sample_out_dir) / "deduplicated"
        output_dir.mkdir(exist_ok=True)
        
        processors = {
            'umi_tools': self._run_umi_tools_dedup,
            'picard_markduplicates': self._run_picard_markdup
        }
        
        if method not in processors:
            logging.warning(f"Unknown deduplication method '{method}' for {sample_id}")
            return input_bam
        
        logging.info(f"Running {method} deduplication for {sample_id}")
        
        if method == 'umi_tools':
            return processors[method](sample_id, input_bam, output_dir, is_paired)
        else:
            return processors[method](sample_id, input_bam, output_dir)


def process_deduplication(sample_id, input_bam, config, sample_out_dir, is_paired=False):
    handler = DeduplicationHandler(config)
    return handler.process(sample_id, input_bam, sample_out_dir, is_paired)