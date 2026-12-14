# TEgment User Manual

TEgment is an command-line RNA-seq pipeline for studying TE expression.

In one workflow, TEgment can:

- preprocess RNA-seq reads,
- align them to the genome,
- quantify genes,
- quantify TEs,
- classify TE-associated transcriptional events,
- run differential expression analysis.

Please note that currently TEgment support only GENCODE annotations, so pipeline sutable only for human and mouse models.

You can run TEgment using this command:

python3 path/to/TEgment/main_pipeline.py --config config.yaml --samplesheet samplesheet.csv

## Before Start

You need:

1. RNA-seq samples (single-end or paired-end)
2. A samplesheet in CSV format.
3. A YAML configuration file.
4. Reference files for your genome and TE annotation.
5. A Linux or HPC environment with the required software installed.

At first, install enviroment using provided YAML file: 

mamba env create -n TEgment -f environment.yml
mamba activate TEgment

## Two Ways To Start The Pipeline

### 1. Start from FASTQ files

Use this mode when you want the full workflow. We suggest to always start from raw reads.

This mode can include:

- quality control,
- trimming,
- rRNA removal,
- alignment,
- gene quantification,
- TE quantification,
- transcript assembly,
- TE classification,
- differential expression.

### 2. Start from BAM files

Use this mode when you already have aligned BAM files and don't have an access to raw reads.

If a sample has a BAM path in the samplesheet, TEgment skips FASTQ preprocessing and STAR alignment for that sample.

## The Samplesheet

The samplesheet is a CSV file describing your samples.

### Required columns

- `sample_id`
- `group`
- `strandedness`

- `fq1`
- `fq2`
or
- `bam`

- `replicate`

### What each column means

- `sample_id`: unique name for the sample. This name will appear in many output filenames.
- `group`: biological condition, for example `control`, `treatement`, `WT`, `KO`. Default groups are `control`, `treatement`, but you can change it in "deseq2_options" section in the YAML config. 
- `strandedness`: library strandedness. Allowed values are `none`, `forward`, `reverse`, `auto`. If `auto` set, TEgment will try to guess a strandness of your data.
- `fq1`: FASTQ path for read 1.
- `fq2`: FASTQ path for read 2 if the data are paired-end.
- `bam`: BAM path if you are starting from aligned data.
- `replicate`: replicate number. If missing, TEgment will generate replicate numbers automatically within each group.

### Important rules

- Every sample must have either `fq1` or `bam`.
- `fq2` is optional. If present, the sample is treated as paired-end.
- If `bam` is present, FASTQ preprocessing and STAR alignment are skipped.
- `group` names must match the names you use later in the config for control and treatment groups.

### How to choose `strandedness`

- Use `forward` if the library is forward-stranded.
- Use `reverse` if the library is reverse-stranded.
- Use `none` if it is unstranded.
- Use `auto` if you want the pipeline to infer the strandedness from the data.

If you already know the library type, it is safer to set it explicitly.

### Example FASTQ samplesheet

sample_id,group,replicate,strandedness,fq1,fq2,bam
CTRL_1,control,1,reverse,/data/CTRL_1_R1.fastq.gz,/data/CTRL_1_R2.fastq.gz,
CTRL_2,control,2,reverse,/data/CTRL_2_R1.fastq.gz,/data/CTRL_2_R2.fastq.gz,
TRT_1,treatment,1,reverse,/data/TRT_1_R1.fastq.gz,/data/TRT_1_R2.fastq.gz,
TRT_2,treatment,2,reverse,/data/TRT_2_R1.fastq.gz,/data/TRT_2_R2.fastq.gz,

### Example BAM samplesheet

sample_id,group,replicate,strandedness,bam
CTRL_1,control,1,reverse,/data/CTRL_1.final.bam
CTRL_2,control,2,reverse,/data/CTRL_2.final.bam
TRT_1,treatment,1,reverse,/data/TRT_1.final.bam
TRT_2,treatment,2,reverse,/data/TRT_2.final.bam

## The Config File

The YAML configuration file tells the pipeline:

- where the reference files are,
- which steps to run,
- where software tools are installed,
- which thresholds and settings to use.

Use config_T2T.yaml as your starting template.

## The Most Important Config Sections

You not usually need to change every key. The most important settings are below.

## 1. Basic project settings

### `output_dir`

Where TEgment writes all results.

Change this for each project.

### `global_threads`

Default number of CPU threads.

### `global_memory_gb`

Default memory budget in GB.

Increase this for large datasets.

### `overwrite`

- `false`: reuse existing outputs when possible.
- `true`: rerun steps and replace outputs.

Use `true` when you changed important parameters and want the pipeline to regenerate outputs.

### `cleanup_intermediate_files`

- `true`: delete many intermediate files at the end to save disk space.
- `false`: keep them.

For a first run, it is safer to set this to `false` so you can inspect intermediate outputs if needed.

## 2. Reference files

### `genome_fasta`

Reference genome sequence.

### `genome_annotation_gtf`

Reference genome annotation. Currently support only GENCODE annotation.

### `telocal_te_locInd`

TE annotation input used by TElocal. locInd can be downloaded from https://www.dropbox.com/scl/fo/jdpgn6fl8ngd3th3zebap/AGsyeyn4HYp9OFwdlmvc4U0/TElocal/prebuilt_indices?rlkey=41oz6ppggy82uha5i3yo1rnlx&e=2&subfolder_nav_tracking=1&st=qq3y1hhi&dl=0

Required for TE quantification.

### `te_locations_file_for_classification`

TE location file used during TE classification. Can be downloaded from https://www.dropbox.com/scl/fo/jdpgn6fl8ngd3th3zebap/ACJd90BZ2kcgQQl_Yo70xcM/TElocal/annotation_tables?dl=0&rlkey=41oz6ppggy82uha5i3yo1rnlx&subfolder_nav_tracking=1

Required if you want the classification stage.

### `sortmerna_db_path`

Reference database for rRNA removal.  Can be downloaded from https://github.com/sortmerna/sortmerna#databases

Needed only if `run_rrna_removal` is `true`.

## 3. Which parts of the pipeline to run

### `run_rrna_removal`

- `true`: remove rRNA reads with SortMeRNA.
- `false`: skip rRNA removal.

Use this if rRNA contamination is expected (e.g. Ribo-/Total RNA libraries) to be substantial or if you want a cleaner set of reads before alignment.

### `run_alignment`

- `true`: run STAR alignment.
- `false`: skip alignment.

If you start from BAM files, this is usually not needed for those samples.

### `run_quantification`

- `true`: quantify genes with featureCounts.
- `false`: skip gene quantification.

Turn this off only if you are not interested in gene expression output.

### `run_te_analysis`

- `true`: quantify TEs with TElocal.
- `false`: skip TE quantification.

### `run_transcriptome_assembly`

- `true`: run StringTie3 transcript assembly and merged assembly.
- `false`: skip transcript assembly.

For TE classification, this should remain `true`.

### `run_te_classification`

- `true`: classify TE-associated transcriptional events.
- `false`: only quantify TEs.

### `run_differential_expression`

- `true`: run DESeq2 analyses.
- `false`: skip DESeq2.

Use this when you want statistical comparison between groups.

### `run_multiqc`

- `true`: create a multi-sample QC report.
- `false`: skip MultiQC.

Useful for checking data quality across all samples.

## 4. Parameters most users are likely to change

## fastp settings

These affect read trimming and filtering.

### `fastp_options`

Turns fastp trimming on or off. If your data already after QC/adapter trimming, switch to `false`

### `length_required`

Minimum read length after trimming.

Higher values are stricter. If set too high, you may lose too many reads.

### `average_qual`

Minimum average read quality.

Higher values are stricter.

### `detect_adapter_for_pe`

Automatic adapter detection for paired-end data.


### `enable_correction`

Error correction for overlapping paired-end reads. Can improve some datasets with reads longer that 100 bp.

## STAR alignment settings

### `out_filter_multimap_nmax`

Maximum number of loci a read can map to and still be kept.

- If too low, you may lose TE signal.
- If too high, you may keep more ambiguous mappings.

Most users can keep the default.

### `win_anchor_multimap_nmax`

Related to how STAR handles splice junction anchors in multimapping contexts.

Most users can keep the default.

### `twopass_mode`

Controls STAR two-pass alignment.

`Basic` is a common and sensible default.

## Strandedness settings

### `check_strandness`

If `true`, TEgment can infer strandedness when the samplesheet says `auto`.

### `strandness_sample_size`

How many reads to sample when inferring strandedness.

Higher values may be more stable but slower.

### `strandness_mapq`

Minimum mapping quality for strandedness inference.

Higher values focus on more confidently mapped reads.

## featureCounts settings

### `feature_type`

Usually `exon`.

Defines what kind of annotated feature is counted for gene expression.

### `attribute_type`

Usually `gene_id`.

Defines which GTF field identifies the gene.

Most users should keep the defaults.

## TElocal settings

### `mode`

Allowed values:

- `multi`
- `uniq`

`multi` (multimapping mode) is often more appropriate because many TE-derived reads map to multiple loci.

`uniq` is more conservative but may lose sensitivity.

### `use_singularity`

If `true`, TElocal is run through a Singularity image. Currently, TEgment was tested only using Singularity image and we suggest to use it.

## DESeq2 settings

### `control_group`

Name of the control group in the samplesheet.

### `deseq2_options.treatment_group`

Name of the treatment group in the samplesheet.

These names must match the `group` column from samplesheet exactly.

### `analysis_type`

Defines which main analyses to run.

Example:

```yaml
analysis_type: "genes,telocal"
```

Meaning:

- `genes`: run gene-level differential expression.
- `telocal`: include the TE-oriented branch.

### `alpha`

Adjusted p-value threshold.

Typical value: `0.05`.

### `lfc_threshold`

Minimum log2 fold change threshold for significance filtering.

A value of `1.0` means a two-fold change threshold.

### `svalue_cutoff`

Threshold used for s-value based summaries when available (used when use_lfc_shrinkage is enabled).

### `use_lfc_shrinkage`

- `true`: use shrunken log2 fold changes.
- `false`: use raw log2 fold changes.

Shrinkage can help when many features have low counts.

### Count filtering settings

- `min_count_sum_for_filtering`
- `min_samples_with_min_count`
- `min_count_per_sample_for_filtering`

These strongly affect how many genes or TEs are retained for DE analysis.

If your TE counts are sparse, changing these filters may greatly affect the results.

## TE classification settings

### `min_overlap_bp`

Minimum overlap in base pairs required when comparing TEs with annotations.

Higher values make the classification stricter.

### `unknown_satellite_keywords`

List of repeat labels to be excluded at early filtering steps.

### `standalone_te_overlap_fraction_tx`

Fraction of transcript overlap with TE required to call a TE more likely to be standalone.

Higher values are stricter.

### `enable_standalone_te_length_filter`

If `true`, standalone candidates are also filtered by expected transcript length.

### `standalone_te_length_ranges_by_superfamily`

Expected length ranges for TE superfamilies such as LINE, SINE, LTR, and DNA transposons.

These settings influence how stringent the standalone TE calls are.

Should be adjusted for your model, in YAML example numbers adjusted for human TEs.

### `classification_step_order`

Order of the classification logic.

Most users should not change this unless they understand the method in detail.

### Group filter settings

- `apply_group_filter_after_each_step`
- `group_filter_min_samples_control`
- `group_filter_min_samples_treatment`
- `group_filter_min_counts_per_sample`
- `run_final_group_filter`

These settings decide how much support a TE feature must have across replicates before it is kept.

If your experiment has few replicates, be careful about making these filters too strict.

## How To Understand The Outputs

The output directory contains both per-sample folders and overall summary folders.

## Files to inspect first

### `pipeline_execution.log`

Main log file.

Check this first if the run fails.

### `pipeline_summary.tsv`

Sample-level summary table.

It helps you quickly assess:

- reads before and after trimming,
- percentage of rRNA reads,
- mapping rates,
- inferred strandedness,
- assigned featureCounts reads.

### `multiqc_report/multiqc_report.html`

Best place for a quick overall QC review of the run.

### `gene_counts_merged/merged_gene_counts.featureCounts.txt`

Merged gene count matrix.

Useful if you want to inspect gene-level expression or use the counts outside TEgment.

### `genes_differential_expression/`

Gene differential expression outputs.

### `TEs_differential_expression/`

TE-related differential expression outputs.

### `classification_results/TE_summary.tsv`

File containing TE classification and quantification for each loci.