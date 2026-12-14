# TEgment

TEgment is a command-line RNA-seq pipeline for studying transposable element (TE) expression at the level of individual loci.

Starting from FASTQ (or BAM) files, it:

1. trims reads and removes rRNA ([fastp](https://github.com/OpenGene/fastp), [SortMeRNA](https://github.com/sortmerna/sortmerna))
2. aligns reads to the genome ([STAR](https://github.com/alexdobin/STAR))
3. counts reads per gene ([featureCounts](https://github.com/ShiLab-Bioinformatics/subread)) and per TE locus ([TElocal](https://github.com/mhammell-laboratory/TElocal))
4. assembles transcripts ([StringTie](https://github.com/gpertea/stringtie))
5. classifies each expressed TE locus by its transcriptional context, e.g. standalone TE, part of a UTR, read-through, or TE–gene chimeric transcript
6. runs differential expression for genes and TEs ([DESeq2](https://github.com/thelovelab/DESeq2))

> **Note:** TEgment currently supports GENCODE-style annotations only, so it is suitable for human and mouse.

The method is described in [Prokopov et al., bioRxiv 2026](https://doi.org/10.64898/2026.09.16.752040) (see [Citation](#citation)).

---

## Contents

- [Requirements](#requirements)
- [Installation](#installation)
- [Reference files](#reference-files)
- [Quick start](#quick-start)
- [The samplesheet](#the-samplesheet)
- [The config file](#the-config-file)
- [Outputs](#outputs)
- [TE classification categories](#te-classification-categories)
- [Tips and troubleshooting](#tips-and-troubleshooting)
- [Tools used](#tools-used)
- [Citation](#citation)
- [License](#license)
- [Contact](#contact)

---

## Requirements

- Linux workstation or HPC
- [conda](https://docs.conda.io) or [mamba](https://mamba.readthedocs.io)
- [Singularity / Apptainer](https://apptainer.org) (used to run TElocal)
- Enough memory for STAR: about 40 GB for a human genome

## Installation

```bash
git clone https://github.com/Transposonandepigenetics-lab/TEgment.git
cd TEgment
mamba env create -n TEgment -f environment.yml
mamba activate TEgment
```

### TElocal Singularity image (`telocal.sif`)

TElocal runs from a Singularity image, which is not part of the conda environment. The image is built from the official TElocal Docker image, [`mhammelllab/telocal`](https://hub.docker.com/r/mhammelllab/telocal) on Docker Hub. Download it once, as described in the [TElocal README](https://github.com/mhammell-laboratory/TElocal#alternative-singularity-installation-for-hpc):

```bash
singularity pull telocal.sif docker://mhammelllab/telocal:latest
```

Then put the path to `telocal.sif` in your config as `singularity_image_telocal`.

TElocal also needs a prebuilt TE index (`.locInd`) and the matching TE locations table (`.locInd.locations`). Both are provided by the TElocal authors:

| What | Link |
|---|---|
| TElocal source code | [github.com/mhammell-laboratory/TElocal](https://github.com/mhammell-laboratory/TElocal) |
| TElocal website (download instructions) | [mghlab.org/software/telocal](https://www.mghlab.org/software/telocal) |
| TElocal Docker image (source of `telocal.sif`) | [hub.docker.com/r/mhammelllab/telocal](https://hub.docker.com/r/mhammelllab/telocal) |
| Prebuilt TE indices (`.locInd`) | [Dropbox: TElocal/prebuilt_indices](https://www.dropbox.com/scl/fo/jdpgn6fl8ngd3th3zebap/AGsyeyn4HYp9OFwdlmvc4U0/TElocal/prebuilt_indices?rlkey=41oz6ppggy82uha5i3yo1rnlx) |
| TE locations tables (`.locInd.locations`) | [Dropbox: TElocal/annotation_tables](https://www.dropbox.com/scl/fo/jdpgn6fl8ngd3th3zebap/ACJd90BZ2kcgQQl_Yo70xcM/TElocal/annotation_tables?rlkey=41oz6ppggy82uha5i3yo1rnlx) |

If the Dropbox links stop working, use the current links on the [TElocal website](https://www.mghlab.org/software/telocal).

## Reference files

Download these once and put their paths in your config file.

| Config key | What it is | Where to get it |
|---|---|---|
| `genome_fasta` | Genome sequence (FASTA) | [GENCODE](https://www.gencodegenes.org) (GRCh38, GRCm39) or [T2T-CHM13](https://github.com/marbl/CHM13) |
| `genome_annotation_gtf` | Gene annotation (GENCODE GTF) | [GENCODE](https://www.gencodegenes.org) |
| `telocal_te_locInd` | TE index for TElocal (`.locInd`) | [TElocal prebuilt indices](https://www.dropbox.com/scl/fo/jdpgn6fl8ngd3th3zebap/AGsyeyn4HYp9OFwdlmvc4U0/TElocal/prebuilt_indices?rlkey=41oz6ppggy82uha5i3yo1rnlx) (instructions on the [TElocal website](https://www.mghlab.org/software/telocal)) |
| `te_locations_file_for_classification` | TE coordinates (`.locInd.locations`) | [TElocal annotation tables](https://www.dropbox.com/scl/fo/jdpgn6fl8ngd3th3zebap/ACJd90BZ2kcgQQl_Yo70xcM/TElocal/annotation_tables?rlkey=41oz6ppggy82uha5i3yo1rnlx) |
| `singularity_image_telocal` | TElocal Singularity image (`telocal.sif`) | `singularity pull`, see [Installation](#installation) |
| `sortmerna_db_path` | rRNA database (only if `run_rrna_removal: true`) | [SortMeRNA databases](https://github.com/sortmerna/sortmerna#databases) |

The TE index, TE locations file and genome must all be from the **same genome build**.

STAR, SortMeRNA and Bowtie2 indices are built automatically on the first run if you do not provide them. To reuse existing ones, set `star_genome_dir`, `sortmerna_index_dir` and `bowtie2_index_prefix` in the config.

## Quick start

**1. Make a samplesheet** (`samplesheet.csv`) describing your samples:

```csv
sample_id,group,replicate,strandedness,fq1,fq2
CTRL_1,control,1,auto,/data/CTRL_1_R1.fastq.gz,/data/CTRL_1_R2.fastq.gz
CTRL_2,control,2,auto,/data/CTRL_2_R1.fastq.gz,/data/CTRL_2_R2.fastq.gz
TRT_1,treatment,1,auto,/data/TRT_1_R1.fastq.gz,/data/TRT_1_R2.fastq.gz
TRT_2,treatment,2,auto,/data/TRT_2_R1.fastq.gz,/data/TRT_2_R2.fastq.gz
```

**2. Make a config file.** Copy `config_T2T.yaml` and edit the paths at the top so they point to your reference files:

```bash
cp config_T2T.yaml my_config.yaml
```

Also set `global_threads` and `global_memory_gb` to match your machine.

**3. Run the pipeline:**

```bash
python3 /path/to/TEgment/main_pipeline.py \
    --config my_config.yaml \
    --samplesheet samplesheet.csv \
    --output_dir results/
```

When the run finishes, start with `results/multiqc_report/multiqc_report.html` (quality control) and `results/classification_results/TE_summary.tsv` (main TE result).

## The samplesheet

A CSV file with one row per sample.

| Column | Required | Description |
|---|---|---|
| `sample_id` | yes | Unique sample name. Used in output file names. |
| `group` | yes | Condition, e.g. `control` / `treatment`. Must match `control_group` and `treatment_group` in the config. |
| `strandedness` | yes | `forward`, `reverse`, `none`, or `auto` (the pipeline detects it from the data). |
| `fq1` | yes* | FASTQ file, read 1. |
| `fq2` | no | FASTQ file, read 2. If present, the sample is treated as paired-end. |
| `bam` | yes* | Aligned BAM file, as an alternative to FASTQ. |
| `replicate` | no | Replicate number. Generated automatically if missing. |

\* Each sample needs either `fq1` or `bam`.

**Starting from BAM files.** If you only have aligned data, give a `bam` path instead of FASTQ files. Trimming, rRNA removal and alignment are skipped for those samples. We recommend starting from FASTQ whenever possible.

```csv
sample_id,group,replicate,strandedness,bam
CTRL_1,control,1,reverse,/data/CTRL_1.bam
CTRL_2,control,2,reverse,/data/CTRL_2.bam
TRT_1,treatment,1,reverse,/data/TRT_1.bam
TRT_2,treatment,2,reverse,/data/TRT_2.bam
```

## The config file

`config_T2T.yaml` is a complete working template (human T2T-CHM13). Most settings can stay at their defaults. These are the ones you are most likely to change:

| Setting | Meaning |
|---|---|
| `global_threads`, `global_memory_gb` | CPU threads and memory (GB) available to the pipeline |
| `overwrite` | `false`: reuse results that already exist. `true`: recompute everything |
| `cleanup_intermediate_files` | `true`: delete large intermediate files (trimmed FASTQ etc.) at the end |
| `run_rrna_removal` | Remove rRNA reads. Recommended for total / ribo-depleted RNA libraries |
| `fastp_options: enable` | Set to `false` if your reads are already trimmed |
| `telocal_options: mode` | `multi` (default, uses multi-mapping reads) or `uniq` (unique reads only) |
| `deseq2_options: control_group`, `treatment_group` | Group names, exactly as written in the samplesheet |
| `deseq2_options: alpha`, `lfc_threshold` | Significance cut-offs: adjusted p-value and log2 fold change |
| `te_classification_options: standalone_te_length_ranges_by_superfamily` | Expected TE transcript lengths. Defaults are for human; adjust for mouse |

Each major step can be switched on or off with a `run_*` flag (`run_alignment`, `run_quantification`, `run_te_analysis`, `run_transcriptome_assembly`, `run_te_classification`, `run_differential_expression`, `run_multiqc`). TE classification needs both `run_te_analysis` and `run_transcriptome_assembly`.

See [MANUAL.md](MANUAL.md) for a description of every parameter.

## Outputs

```
results/
├── pipeline_execution.log          # full log – look here first if something fails
├── pipeline_summary.tsv            # per-sample read counts, rRNA %, mapping rates, strandedness
├── multiqc_report/                 # multiqc_report.html – QC overview of all samples
├── gene_counts_merged/             # gene count matrices (raw, CPM, DESeq2-normalised)
├── genes_differential_expression/  # DESeq2 results, volcano and PCA plots for genes
├── TEs_differential_expression/    # DESeq2 results and plots for TEs
├── classification_results/
│   └── TE_summary.tsv              # main TE table – one row per expressed TE locus
└── <sample_id>/                    # per-sample files: alignment, counts, coverage tracks, ...
```

`TE_summary.tsv` columns:

| Column | Description |
|---|---|
| `TE_name` | TE locus identifier (from the TElocal annotation) |
| `Chrom`, `Start`, `End`, `Strand` | Genomic position |
| `AssemblyTranscripts` | Assembled transcripts overlapping the TE |
| `RefGenes` | Annotated genes those transcripts belong to |
| `Classification` | Transcriptional context of the TE (see below) |
| `Significance`, `Padj`, `Log2FoldChange` | Differential expression result (treatment vs control) |

## TE classification categories

Each expressed TE locus is tested against the steps below in order and gets the label of the first one it matches.

| `Classification` value | Meaning |
|---|---|
| `classify_unknown_satellite_tes` | Not a TE: satellite, simple repeat, low-complexity or unknown repeat |
| `classify_by_rrna` | Overlaps rRNA |
| `classify_readthrough` | Inside a read-through transcript running past the end of a gene |
| `classify_by_ref_3utr` | Part of an annotated 3′ UTR |
| `classify_by_ref_5utr` | Part of an annotated 5′ UTR |
| `classify_standalone_tes` | Transcribed on its own, as an autonomous TE transcript |
| `classify_by_ref_lnc_exons` | Part of an annotated lncRNA exon |
| `classify_by_ref_pseudogene_exons` | Part of an annotated pseudogene exon |
| `classify_intron_retention` | In a retained intron |
| `classify_chimeric_initiation` | TE–gene chimeric transcript that starts in the TE |
| `classify_chimeric_termination` | TE–gene chimeric transcript that ends in the TE |
| `classify_chimeric_exonized` | TE spliced into a gene transcript as a new exon |
| `classify_chimeric_exonic` | TE overlapping an exon of a gene transcript |
| `unclassified` | None of the above |

## Tips and troubleshooting

- **The run failed.** Open `pipeline_execution.log` in the output directory; the last lines show which step failed and why.
- **Resuming.** Run the same command again. With `overwrite: false`, finished steps are skipped.
- **Changed a parameter?** Set `overwrite: true` (or use a new output directory) so results are recomputed.
- **First run.** Set `cleanup_intermediate_files: false` so you can inspect intermediate files.
- **Strandedness.** If you know your library type, set it explicitly instead of `auto`.
- **Group names.** The `group` column must match `control_group` / `treatment_group` in the config exactly.
- **Single-end data.** Set `fragment_length_se_telocal` under `telocal_options` to your average fragment length.

## Tools used

TEgment runs these tools for you. All except TElocal are installed by `environment.yml`.

| Step | Tool |
|---|---|
| Read QC and trimming | [fastp](https://github.com/OpenGene/fastp), [FastQC](https://github.com/s-andrews/FastQC) (optional) |
| rRNA removal | [SortMeRNA](https://github.com/sortmerna/sortmerna) |
| UMI handling and deduplication (optional) | [UMI-tools](https://github.com/CGATOxford/UMI-tools), [Picard](https://github.com/broadinstitute/picard) |
| Alignment | [STAR](https://github.com/alexdobin/STAR), [SAMtools](https://github.com/samtools/samtools) |
| Spurious spliced-alignment filtering | [EASTR](https://github.com/ishinder/EASTR), [Bowtie2](https://github.com/BenLangmead/bowtie2) |
| Strandedness detection | [RSeQC](https://rseqc.sourceforge.net) |
| Coverage tracks | [deepTools](https://github.com/deeptools/deepTools) |
| Gene quantification | [featureCounts (Subread)](https://github.com/ShiLab-Bioinformatics/subread) |
| TE quantification | [TElocal](https://github.com/mhammell-laboratory/TElocal) |
| Transcript assembly | [StringTie](https://github.com/gpertea/stringtie), [GffCompare](https://github.com/gpertea/gffcompare) |
| TE classification | TEgment, using [bedtools](https://github.com/arq5x/bedtools2) |
| Differential expression | [DESeq2](https://github.com/thelovelab/DESeq2) |
| QC report | [MultiQC](https://github.com/MultiQC/MultiQC) |

## Citation

If you use TEgment, please cite:

> Prokopov D, Moussa A, Tunbak H, Leddy E, Deniz O. **TEgment dissects transposable element reactivation upon CDK9 inhibition in acute myeloid leukemia.** *bioRxiv* (2026). doi: [10.64898/2026.09.16.752040](https://doi.org/10.64898/2026.09.16.752040). Full text: [biorxiv.org](https://www.biorxiv.org/content/10.64898/2026.09.16.752040v1.full)

```bibtex
@article{Prokopov2026TEgment,
  author  = {Prokopov, D. and Moussa, A. and Tunbak, H. and Leddy, E. and Deniz, O.},
  title   = {TEgment dissects transposable element reactivation upon CDK9 inhibition in acute myeloid leukemia},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {10.64898/2026.09.16.752040},
  url     = {https://www.biorxiv.org/content/10.64898/2026.09.16.752040v1}
}
```

Please also cite the tools TEgment relies on (see [Tools used](#tools-used)).

## License

## Contact

Dmitry Prokopov – [d.prokopov@qmul.ac.uk](mailto:d.prokopov@qmul.ac.uk)

For bugs and questions you can also [open an issue](https://github.com/Transposonandepigenetics-lab/TEgment/issues).
