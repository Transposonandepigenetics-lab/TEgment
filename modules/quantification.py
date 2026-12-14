import os
import logging
import subprocess
import shutil
from .utils import run_command, check_file_exists, get_tool_path, PipelineError, get_threads_for_tool


class StrandnessInference:
    STRAND_MAP = {"none": "0", "forward": "1", "reverse": "2"}
    
    @staticmethod
    def get_featurecounts_param(strandedness):
        return StrandnessInference.STRAND_MAP.get(strandedness.lower(), "0")
    
    @staticmethod
    def infer_from_rseqc(sample_id, bam_file, bed_file, config, temp_dir):
        os.makedirs(temp_dir, exist_ok=True)
        
        script_path = config.get("tool_paths", {}).get("rseqc_infer_experiment_path", "infer_experiment.py")
        executable = StrandnessInference._get_executable(script_path)
        
        cmd = executable + [
            "-i", bam_file,
            "-r", bed_file,
            "-s", str(config.get("strandness_sample_size", 200000)),
            "-q", str(config.get("strandness_mapq", 30))
        ]
        
        stdout_file = os.path.join(temp_dir, f"{sample_id}_infer_experiment.stdout.log")
        stderr_file = os.path.join(temp_dir, f"{sample_id}_infer_experiment.stderr.log")
        
        try:
            with open(stdout_file, "w") as out_f, open(stderr_file, "w") as err_f:
                result = subprocess.run(cmd, stdout=out_f, stderr=err_f, text=True, cwd=temp_dir)
            
            if result.returncode != 0:
                with open(stderr_file) as f:
                    error_msg = f.read()
                raise PipelineError(f"RSeQC failed for {sample_id}: {error_msg}")
            
            with open(stdout_file) as f:
                output = f.read()
                
        except FileNotFoundError as e:
            raise PipelineError(f"RSeQC command not found for {sample_id}: {e}")
        except Exception as e:
            raise PipelineError(f"RSeQC execution failed for {sample_id}: {e}")
        
        return StrandnessInference._parse_rseqc_output(output, sample_id)
    
    @staticmethod
    def _get_executable(script_path):
        if os.path.isabs(script_path) and os.path.isfile(script_path):
            return ["python", script_path]
        if shutil.which(script_path):
            return [script_path]
        if os.path.isfile(script_path):
            return ["python", os.path.abspath(script_path)]
        raise PipelineError(f"RSeQC script not found: {script_path}")
    
    @staticmethod
    def _parse_rseqc_output(output, sample_id):
        lines = [line for line in output.strip().splitlines() if line]
        is_paired = "PairEnd Data" in output
        
        sense_fraction = 0.0
        antisense_fraction = 0.0
        
        for line in lines:
            if "Fraction of reads failed to determine:" in line:
                continue
            elif StrandnessInference._is_sense_line(line, is_paired):
                try:
                    sense_fraction = float(line.split(":", 1)[1].strip().split()[0])
                except (ValueError, IndexError):
                    continue
            elif StrandnessInference._is_antisense_line(line, is_paired):
                try:
                    antisense_fraction = float(line.split(":", 1)[1].strip().split()[0])
                except (ValueError, IndexError):
                    continue

        logging.info(f"RSeQC results for {sample_id}: Sense={sense_fraction:.2f}, Antisense={antisense_fraction:.2f}")

        total_explained = sense_fraction + antisense_fraction
        
        strand = "none"
# strand_bias_threshold can be increased to 0.75-0.8       
        if total_explained > 1e-6:
            strand_bias_threshold = 0.7
            sense_ratio = sense_fraction / total_explained
            antisense_ratio = antisense_fraction / total_explained
            
            if sense_ratio > strand_bias_threshold:
                strand = "forward"
            elif antisense_ratio > strand_bias_threshold:
                strand = "reverse"

        if strand == "none":
            logging.warning(f"Ambiguous strandedness for {sample_id}. Defaulting to 'none'")

        logging.info(f"Inferred strandedness for {sample_id}: {strand}")
        return strand
    
    @staticmethod
    def _is_sense_line(line, is_paired):
        if is_paired:
            return "Fraction of reads explained by \"1++,1--,2+-,2-+\"" in line
        return "Fraction of reads explained by \"++,--\"" in line
    
    @staticmethod
    def _is_antisense_line(line, is_paired):
        if is_paired:
            return "Fraction of reads explained by \"1+-,1-+,2++,2--\"" in line
        return "Fraction of reads explained by \"+-, -+\"" in line


class BEDConverter:
    @staticmethod
    def get_bed_file(config, temp_dir):
        if config.get("rseqc_bed_annotation"):
            bed_file = config["rseqc_bed_annotation"]
            check_file_exists(bed_file, "RSeQC BED annotation")
            return bed_file, False
        
        return BEDConverter._convert_gtf_to_bed(config, temp_dir)
    
    @staticmethod
    def _convert_gtf_to_bed(config, temp_dir):
        logging.info("Converting GTF to BED for RSeQC")
        gtf_file = config["genome_annotation_gtf"]
        bed_file = os.path.join(temp_dir, "annotation_for_rseqc.bed")
        
        if os.path.exists(bed_file) and not config.get("overwrite", False):
            return bed_file, True
        
        if BEDConverter._try_convert2bed(gtf_file, bed_file, config):
            return bed_file, True
        
        if BEDConverter._try_awk_conversion(gtf_file, bed_file):
            return bed_file, True
        
        raise PipelineError("Failed to convert GTF to BED. Provide BED file via 'rseqc_bed_annotation'")
    
    @staticmethod
    def _try_convert2bed(gtf_file, bed_file, config):
        converter = get_tool_path("convert2bed", config)
        if not shutil.which(converter):
            return False
        
        try:
            with open(gtf_file) as gtf_h, open(bed_file, "w") as bed_h:
                result = subprocess.run([converter, "--input=gtf"], 
                                      stdin=gtf_h, stdout=bed_h, 
                                      stderr=subprocess.PIPE, text=True)
            if result.returncode == 0:
                check_file_exists(bed_file, "Converted BED")
                return True
        except Exception:
            pass
        return False
    
    @staticmethod
    def _try_awk_conversion(gtf_file, bed_file):
        awk_cmd = (r'awk \'BEGIN{OFS="\t"} $3=="exon" {'
                  r'match($0, /gene_id "([^"]+)"/, gid); '
                  r'match($0, /transcript_id "([^"]+)"/, tid); '
                  r'print $1, $4-1, $5, gid[1]"_"tid[1], "0", $7}\'')
        
        try:
            with open(gtf_file) as gtf_h, open(bed_file, "w") as bed_h:
                result = subprocess.run(awk_cmd, stdin=gtf_h, stdout=bed_h, 
                                      stderr=subprocess.PIPE, shell=True, text=True)
            if result.returncode == 0:
                check_file_exists(bed_file, "Converted BED (awk)")
                return True
        except Exception:
            pass
        return False


class FeatureCounter:
    @staticmethod
    def run(sample_id, bam_file, strandedness, config, out_dir):
        logging.info(f"Running featureCounts for sample: {sample_id}")
        os.makedirs(out_dir, exist_ok=True)
        
        options = config.get("featurecounts_options", {})
        counts_file = os.path.join(out_dir, f"{sample_id}_featurecounts.txt")
        summary_file = f"{counts_file}.summary"
        
        if (os.path.exists(counts_file) and os.path.exists(summary_file) 
            and not config.get("overwrite", False)):
            logging.info(f"featureCounts output exists for {sample_id}. Skipping")
            return counts_file
        
        is_paired = FeatureCounter._is_paired_end(bam_file, config)
        cmd = FeatureCounter._build_command(sample_id, bam_file, strandedness, 
                                          config, options, counts_file, is_paired, out_dir)
        
        run_command(cmd, f"featureCounts_{sample_id}", out_dir)
        
        for file_path in (counts_file, summary_file):
            check_file_exists(file_path, f"featureCounts output for {sample_id}")
        
        temp_dir = os.path.join(out_dir, "fc_temp")
        FeatureCounter._cleanup_temp_dir(temp_dir)
        
        FeatureCounter._update_header(counts_file, sample_id)
        logging.info(f"featureCounts completed for sample: {sample_id}")
        return counts_file
    
    @staticmethod
    def _is_paired_end(bam_file, config):
        try:
            samtools = get_tool_path("samtools", config)
            threads = get_threads_for_tool("samtools_view_fc", config, {})
            cmd = [samtools, "view", "-@", str(max(1, threads - 1)), 
                  "-c", "-f", "0x2", "-F", "0x4", bam_file]
            result = subprocess.run(cmd, capture_output=True, text=True)
            
            is_paired = result.returncode == 0 and int(result.stdout.strip()) > 0
            logging.info(f"BAM {bam_file} detected as {'paired-end' if is_paired else 'single-end'}")
            return is_paired
        except Exception as e:
            logging.warning(f"Could not determine pairedness for {bam_file}: {e}")
            return False
    
    @staticmethod
    def _build_command(sample_id, bam_file, strandedness, config, options, 
                      counts_file, is_paired, out_dir):
        fc_path = get_tool_path("featureCounts", config)
        threads = get_threads_for_tool("featureCounts", config, options)
        strand_param = StrandnessInference.get_featurecounts_param(strandedness)
        
        temp_dir = os.path.join(out_dir, "fc_temp")
        os.makedirs(temp_dir, exist_ok=True)
        
        cmd = [
            fc_path, "-a", config["genome_annotation_gtf"], "-o", counts_file,
            "-s", strand_param,
            "-t", options.get("feature_type", "exon"),
            "-g", options.get("attribute_type", "gene_id"),
            "-T", str(threads), "--tmpDir", temp_dir
        ]
        
        if is_paired:
            cmd.extend(["-p", "--countReadPairs"])
        
        if extra_params := options.get("extra_params"):
            cmd.extend(extra_params.split())
        
        cmd.append(bam_file)
        return cmd
    
    @staticmethod
    def _cleanup_temp_dir(temp_dir):
        """Clean up temporary directory."""
        if os.path.isdir(temp_dir):
            try:
                shutil.rmtree(temp_dir)
                logging.debug(f"Removed temporary directory: {temp_dir}")
            except OSError as e:
                logging.warning(f"Could not remove temporary directory {temp_dir}: {e}")
    
    @staticmethod
    def _update_header(counts_file, sample_id):
        try:
            with open(counts_file) as f:
                lines = f.readlines()
            
            header_idx = next(i for i, line in enumerate(lines) if not line.startswith("#"))
            header = lines[header_idx].strip().split("\t")
            header[-1] = sample_id
            lines[header_idx] = "\t".join(header) + "\n"
            
            with open(counts_file, "w") as f:
                f.writelines(lines)
            
            logging.info(f"Updated featureCounts header for {sample_id}")
        except Exception as e:
            logging.error(f"Failed to update featureCounts header for {sample_id}: {e}")


def process_quantification_for_sample(sample, config, sample_out_dir, final_bam_path, bed_annotation_file):
    sample_id = sample["sample_id"]
    strand = sample.get("strandedness", "auto").lower()
    quant_dir = os.path.join(sample_out_dir, "quantification")
    os.makedirs(quant_dir, exist_ok=True)
    
    if strand == "auto":
        if not config.get("check_strandness", True):
            logging.warning(f"Strandness check disabled for {sample_id}. Using 'none'")
            strand = "none"
        else:
            if not bed_annotation_file:
                raise PipelineError(f"BED annotation required for auto strandedness: {sample_id}")
            
            temp_dir = os.path.join(quant_dir, "strand_inference_temp")
            strand = StrandnessInference.infer_from_rseqc(sample_id, final_bam_path, 
                                                        bed_annotation_file, config, temp_dir)
            sample["inferred_strandedness"] = strand
            
            FeatureCounter._cleanup_temp_dir(temp_dir)
    
    sample["resolved_strandedness"] = strand
    
    counts_file = None
    if config.get("run_quantification", True):
        counts_file = FeatureCounter.run(sample_id, final_bam_path, strand, config, quant_dir)
    else:
        logging.info(f"Skipping featureCounts for sample {sample_id}")
    
    return counts_file, sample