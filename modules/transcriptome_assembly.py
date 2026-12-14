import os
import re
import logging
import shutil
from pathlib import Path
from .utils import (
    run_command, check_file_exists, get_tool_path, PipelineError,
    get_threads_for_tool, build_singularity_cmd
)


class TranscriptomeAssemblyProcessor:
    def __init__(self, config, main_output_dir):
        self.config = config
        self.main_output_dir = Path(main_output_dir)
        self.assembly_dir = self.main_output_dir / "transcriptome_assembly"
        self.stringtie_opts = config.get('stringtie_options', {})
        
    def process_samples(self, samples_data_list):
        if not self.config.get('run_transcriptome_assembly', False):
            logging.info("Transcriptome assembly module disabled")
            return None, samples_data_list

        logging.info("===== Starting Transcriptome Assembly Module =====")
        
        self.assembly_dir.mkdir(exist_ok=True)
        assembled_gtfs = []
        updated_samples = []

        for sample_info in samples_data_list:
            sample_id = sample_info['sample_id']
            bam_path = sample_info.get('final_bam_path')
            
            if not self._validate_sample_bam(sample_id, bam_path):
                updated_samples.append(sample_info)
                continue

            sample_dir = self.main_output_dir / sample_id
            
            assembled_gtf = self._process_stringtie_assembly(
                sample_id, bam_path, sample_info, sample_dir
            )
            
            if assembled_gtf:
                assembled_gtfs.append(assembled_gtf)
                
            updated_samples.append(sample_info)

        merged_gtf = self._merge_assemblies(assembled_gtfs) if assembled_gtfs else None
        
        logging.info("===== Transcriptome Assembly Module Finished =====")
        return merged_gtf, updated_samples

    def _validate_sample_bam(self, sample_id, bam_path):
        if not bam_path or not Path(bam_path).exists():
            logging.error(f"Invalid BAM path for {sample_id}: {bam_path}")
            return False
        return True

    def _process_stringtie_assembly(self, sample_id, input_bam, sample_info, sample_dir):
        if not self.stringtie_opts.get('enable_assembly', False):
            logging.info(f"StringTie assembly disabled for {sample_id}")
            return None

        assembly_dir = sample_dir / "stringtie_assembly"
        
        try:
            return self._run_stringtie_assembly(sample_id, input_bam, sample_info, assembly_dir)
        except Exception as e:
            logging.error(f"StringTie assembly failed for {sample_id}: {e}")
            return None

    def _run_stringtie_assembly(self, sample_id, input_bam, sample_info, assembly_dir):
        assembly_dir.mkdir(exist_ok=True)
        
        output_gtf = assembly_dir / f"{sample_id}_stringtie_assembly.gtf"
        abund_output = assembly_dir / f"{sample_id}_stringtie_abund.tab"

        if self._should_skip_existing(output_gtf, 'assembly'):
            return str(output_gtf)

        cmd = self._build_stringtie_command(input_bam, output_gtf, abund_output, sample_info)
        
        run_command(cmd, f"StringTie_Assembly_{sample_id}", str(assembly_dir))
        check_file_exists(str(output_gtf), f"StringTie assembly GTF for {sample_id}")

        if self.stringtie_opts.get('assembly_use_reference_gtf', True):
            self._filter_low_coverage_transcripts(output_gtf, sample_id)

        sample_info['stringtie_assembled_gtf_path'] = str(output_gtf)
        return str(output_gtf)

    def _build_stringtie_command(self, input_bam, output_gtf, abund_output, sample_info):
        cmd = [
            get_tool_path("stringtie", self.config),
            input_bam,
            "-o", str(output_gtf),
            "-A", str(abund_output)
        ]

        threads = get_threads_for_tool('stringtie', self.config, self.stringtie_opts)
        if threads:
            cmd.extend(["-p", str(threads)])

        if self.stringtie_opts.get('assembly_use_reference_gtf', True):
            reference_gtf = self.stringtie_opts.get('reference_gtf') or self.config.get('genome_annotation_gtf')
            if reference_gtf:
                check_file_exists(reference_gtf, "Reference GTF for assembly")
                cmd.extend(["-G", reference_gtf])

        cmd.extend([
            "-j", str(self.stringtie_opts.get('assembly_junction_base_min_coverage', 1)),
            "-c", str(self.stringtie_opts.get('assembly_min_read_coverage', 2.5)),
            "-f", str(self.stringtie_opts.get('assembly_min_isoform_fraction_of_bundle', 0.01)),
            "-m", str(self.stringtie_opts.get('assembly_min_length', 200))
        ])

        if self.stringtie_opts.get('assembly_disable_trimming', False):
            cmd.append("-t")

        strandedness = sample_info.get('resolved_strandedness', 'none').lower()
        if strandedness == "forward":
            cmd.append("--fr")
        elif strandedness == "reverse":
            cmd.append("--rf")

        if self.stringtie_opts.get('nascent_aware', False):
            logging.info(f"Nascent-aware assembly enabled for {sample_info.get('sample_id', 'current sample')}. Adding -N flag to StringTie command.")
            cmd.append("-N")

        if self.stringtie_opts.get('assembly_extra_params'):
            cmd.extend(self.stringtie_opts['assembly_extra_params'].split())

        return cmd

    def _filter_low_coverage_transcripts(self, gtf_path, sample_id):
        min_cov = float(self.stringtie_opts.get('assembly_min_transcript_coverage', 1.0))
        gtf_path = Path(gtf_path)
        tmp_path = gtf_path.with_suffix('.filtered_tmp.gtf')
        skipping = False
        kept = 0
        dropped = 0

        with open(gtf_path, 'r') as fh_in, open(tmp_path, 'w') as fh_out:
            for line in fh_in:
                if line.startswith('#'):
                    fh_out.write(line)
                    continue
                fields = line.split('\t')
                if len(fields) < 3:
                    fh_out.write(line)
                    continue
                feature = fields[2]
                if feature == 'transcript':
                    skipping = False
                    m = re.search(r'cov "([^"]+)"', line)
                    if m and float(m.group(1)) < min_cov:
                        skipping = True
                        dropped += 1
                        continue
                    kept += 1
                    fh_out.write(line)
                elif feature == 'exon':
                    if skipping:
                        continue
                    fh_out.write(line)
                else:
                    fh_out.write(line)

        shutil.move(str(tmp_path), str(gtf_path))
        logging.info(
            f"Coverage filter ({min_cov}) for {sample_id}: "
            f"kept {kept} transcripts, dropped {dropped} transcripts"
        )

    def _merge_assemblies(self, gtf_files):
        merger_tool = self.stringtie_opts.get('merger_tool', 'stringtie')
        logging.info(f"Selected assembly merger tool: {merger_tool}")

        if not self.stringtie_opts.get('enable_merge', False):
            logging.info("Assembly merging disabled.")
            return None

        if not gtf_files:
            logging.warning("No GTF files provided for merge.")
            return None

        merge_dir = self.assembly_dir / "assembly_merged"
        merge_dir.mkdir(exist_ok=True)
        
        try:
            if merger_tool == 'gffcompare':
                return self._run_gffcompare_merge(gtf_files, merge_dir)
            else:
                return self._run_stringtie_merge(gtf_files, merge_dir)
        except Exception as e:
            logging.error(f"Assembly merging with {merger_tool} failed: {e}")
            return None
        
    def _run_gffcompare_merge(self, gtf_files, merge_dir):
        output_prefix = merge_dir / "gffcompare_merged"
        output_gtf = output_prefix.with_suffix('.combined.gtf')

        if self._should_skip_existing(output_gtf, 'merge'):
            return str(output_gtf)
            
        mergelist_path = self._create_mergelist(gtf_files, merge_dir)
        if not mergelist_path:
            return None
            
        reference_gtf = self.stringtie_opts.get('reference_gtf') or self.config.get('genome_annotation_gtf')
        if not reference_gtf or not os.path.exists(reference_gtf):
            raise PipelineError("Reference GTF file is required for gffcompare merge but not found.")

        cmd = [
            get_tool_path("gffcompare", self.config),
            "-r", reference_gtf,
            "-o", str(output_prefix),
            "-i", str(mergelist_path)
        ]
        
        run_command(cmd, "gffcompare_Merge", str(merge_dir))
        check_file_exists(str(output_gtf), "Merged gffcompare GTF")

        mergelist_path.unlink()
            
        self.config['_internal_merged_assembly_gtf'] = str(output_gtf)
        return str(output_gtf)


    def _run_stringtie_merge(self, gtf_files, merge_dir):
        output_name = self.stringtie_opts.get('merge_output_gtf_name', 'merged_assembly.gtf')
        stringtie_output_gtf = merge_dir / output_name

        if self._should_skip_existing(stringtie_output_gtf, 'merge'):
             pass
        else:
            mergelist_path = self._create_mergelist(gtf_files, merge_dir)
            if not mergelist_path:
                return None

            cmd = self._build_merge_command(mergelist_path, stringtie_output_gtf)
            
            run_command(cmd, "StringTie_Merge", str(merge_dir))
            check_file_exists(str(stringtie_output_gtf), "Merged StringTie GTF")
            
            mergelist_path.unlink()
        
        logging.info("Running gffcompare on the StringTie-merged GTF to add reference annotations.")
        
        output_prefix = merge_dir / "gffcompare_on_stringtie_merge"
        annotated_gtf = output_prefix.with_suffix('.annotated.gtf')

        if self._should_skip_existing(annotated_gtf, 'merge'):
            self.config['_internal_merged_assembly_gtf'] = str(annotated_gtf)
            return str(annotated_gtf)

        reference_gtf = self.stringtie_opts.get('reference_gtf') or self.config.get('genome_annotation_gtf')
        if not reference_gtf or not os.path.exists(reference_gtf):
            raise PipelineError("Reference GTF file is required for gffcompare annotation but not found.")

        cmd = [
            get_tool_path("gffcompare", self.config),
            "-r", reference_gtf,
            "-o", str(output_prefix),
            str(stringtie_output_gtf)
        ]
        
        run_command(cmd, "Gffcompare_Annotation_of_StringTieMerge", str(merge_dir))
        check_file_exists(str(annotated_gtf), "Annotated Merged GTF")
        
        self.config['_internal_merged_assembly_gtf'] = str(annotated_gtf)
        return str(annotated_gtf)

    def _create_mergelist(self, gtf_files, merge_dir):
        mergelist_path = merge_dir / "stringtie_mergelist.txt"
        valid_gtfs = [
            Path(gtf).resolve() for gtf in gtf_files
            if gtf and Path(gtf).exists() and Path(gtf).stat().st_size > 0
        ]

        if not valid_gtfs:
            logging.error("No valid GTF files for merge")
            return None

        with open(mergelist_path, 'w') as f:
            for gtf_path in valid_gtfs:
                f.write(f"{gtf_path}\n")

        return mergelist_path

    def _build_merge_command(self, mergelist_path, output_gtf):
        cmd = [
            get_tool_path("stringtie", self.config),
            "--merge",
            str(mergelist_path),
            "-o", str(output_gtf)
        ]

        threads = get_threads_for_tool('stringtie_merge', self.config, self.stringtie_opts)
        if threads:
            cmd.extend(["-p", str(threads)])

        if self.stringtie_opts.get('merge_use_reference_gtf', True):
            reference_gtf = self.stringtie_opts.get('reference_gtf') or self.config.get('genome_annotation_gtf')
            if reference_gtf:
                check_file_exists(reference_gtf, "Reference GTF for merge")
                cmd.extend(["-G", reference_gtf])

        cmd.extend([
            "-F", str(self.stringtie_opts.get('merge_min_input_transcripts_in_bundle', 1)),
            "-f", str(self.stringtie_opts.get('merge_min_isoform_abundance', 0.01)),
            "-m", str(self.stringtie_opts.get('merge_min_length', 50)),
            "-l", self.stringtie_opts.get('merge_label_prefix', "MSTRG")
        ])

        if self.stringtie_opts.get('merge_extra_params'):
            cmd.extend(self.stringtie_opts['merge_extra_params'].split())

        return cmd

    def _should_skip_existing(self, output_path, operation_type):
        if not Path(output_path).exists():
            return False
            
        overwrite_key = f'overwrite_{operation_type}_output'
        global_overwrite = self.config.get('overwrite', False)
        specific_overwrite = (
            self.eastr_opts.get(overwrite_key, False) if 'eastr' in operation_type
            else self.stringtie_opts.get(overwrite_key, False)
        )
        
        if not (global_overwrite or specific_overwrite):
            logging.info(f"Skipping existing {operation_type} output: {output_path}")
            return True
            
        return False

    def _should_overwrite(self, operation_type):
        overwrite_key = f'overwrite_{operation_type}'
        return (
            self.config.get('overwrite', False) or
            self.eastr_opts.get(overwrite_key, False)
        )


def process_transcriptome_assembly(samples_data_list, config, main_output_dir):
    processor = TranscriptomeAssemblyProcessor(config, main_output_dir)
    return processor.process_samples(samples_data_list)