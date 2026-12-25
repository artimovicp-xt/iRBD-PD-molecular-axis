# Upstream RNA sequencing

The manuscript reports 103 specimens from 87 participants, with 13 specimens excluded during quality control. The archived analytical metadata cover a later stage with 92 rows for 76 participants. Two iRBD rows lack count columns. These are separate accounting stages. The metadata alone cannot independently verify the initial totals or all exclusions.

The analysis includes 90 profiles from 74 participants (20 HC, 20 PD, 34 iRBD index samples and 16 iRBD follow-up samples).

## Protocol recorded in the study methods

| Step | Tool | Version | Documented settings |
|---|---|---|---|
| Read QC | FastQC | 0.12.1 | per-lane, standard modules |
| Adapter/quality trimming | fastp | 1.0.1 | defaults as configured at the time; per-sample JSON/HTML reports |
| Alignment | STAR (two-pass) | 2.7.11b | GRCh38 reference genome; Ensembl annotation (GTF); two-pass basic mode |
| Quantification | Salmon | 1.10.3 | transcript-level quantification with GC-fragment-bias correction (`--gcBias`) against the GRCh38 transcriptome |
| Gene-level aggregation | tximport (R/Bioconductor) | 1.34.0 (as pinned in `environment/renv.lock`) | `type = "salmon"`, countsFromAbundance = length-scaled estimated counts; one-to-one Ensembl gene-id -> HGNC symbol mapping |
| Multi-sample QC report | MultiQC | 1.34 | aggregated FastQC/fastp/STAR/Salmon metrics |
| Downstream entry point | — | — | `counts_combined_raw.csv` (raw estimated gene-level counts, Ensembl ids with version suffix, 90 sample columns) |

## Study inputs

The controlled count matrix and curated metadata are the starting point for the [downstream analyses](../README.md#controlled-inputs). The archive does not contain the original FASTQ files, command history or individual QC metrics needed to reconstruct the exclusions.
