# iRBD-PD-molecular-axis

[![DOI](https://zenodo.org/badge/github/1510713324.svg)](https://doi.org/10.5281/zenodo.25619351)

Whole-blood RNA sequencing workflows for studying transcriptional variation and longitudinal changes in isolated REM sleep behaviour disorder and Parkinson’s disease.

The study examines how whole-blood gene expression varies among 34 people with isolated REM sleep behaviour disorder (iRBD) and how it changes over time in 16 of them. Profiles from 20 healthy controls and 20 people with Parkinson’s disease define the reference axis. The molecular scores were not evaluated as predictors of phenoconversion.

**Version 1.0.0**

## Start here

- [Match figures and tables to scripts](docs/manuscript_code_map.md)
- [Review the evidence for each result](verification/verification_manifest.tsv) and [interpret the verification labels](REPRODUCIBILITY.md)
- [Identify original and reconstructed scripts](PROVENANCE.md)
- [Set up the environment](#requirements) and [run the synthetic example](#execution)

Start with the synthetic cohort to check your setup. Study analyses require controlled inputs. Some results use [separate scripts](#separate-analyses-and-controlled-inputs) or archived intermediate files.

## Requirements

- Python >= 3.11 (see `environment/environment.yml`: numpy 2.1, pandas 2.3,
  scikit-learn 1.7, scanpy 1.10, decoupler 1.8)
- R >= 4.4 with Bioconductor DESeq2 1.46, fgsea 1.32, tximport 1.34, limma,
  edgeR, WGCNA (CRAN, plus Bioconductor `impute`, `preprocessCore`);
  BayesPrism optional (GitHub Danko-Lab/BayesPrism) — see
  `environment/renv.lock`.

```bash
conda env create -f environment/environment.yml
conda activate rbd-axis
python run_analysis.py --mode demo --stages cohort
```

The cohort example uses the included synthetic inputs. Expect 90 samples from 74 synthetic participants. The R version inventory in `environment/renv.lock` documents selected packages and does not guarantee a complete environment restore.

## Execution

Run the synthetic workflow from the repository root with the Python and R dependencies installed.

```bash
python run_analysis.py --mode demo
```

The demo writes to `outputs_demo/`. To run selected stages, pass a comma-separated list in dependency order, for example `--stages cohort,de,pathway`. See `python run_analysis.py --help` for the full list. A successful exit confirms that the selected commands completed. Restricted analyses may skip computations in demo mode.

## Manuscript results and supporting code

The **cross-sectional analysis** included 74 participants (20 HC, 20 PD and 34 iRBD). Each participant with iRBD contributed their first available sample. A second sample from 16 of these participants brought the total to 90 RNA profiles. For differential expression, the PD versus HC contrast came from a model fitted to 71 baseline samples, while the iRBD versus HC contrast used the 74-participant index cohort.

| Manuscript result | Code |
|---|---|
| Baseline differential expression (PD vs HC, 198 genes at FDR < 0.05) | [`src/02_differential_expression/deseq2_original_71baseline.R`](src/02_differential_expression/deseq2_original_71baseline.R) |
| Index differential expression (iRBD vs HC, 111 genes at FDR < 0.05) | [`src/02_differential_expression/deseq2_primary.R`](src/02_differential_expression/deseq2_primary.R) |
| Pathway enrichment (fgsea; Hallmark + Reactome) | [`src/03_pathway/run_fgsea.R`](src/03_pathway/run_fgsea.R) |
| WGCNA modules and module–axis associations (MEpink, MEbrown) | [`src/04_wgcna/run_wgcna.R`](src/04_wgcna/run_wgcna.R) construction; archived modules |
| Molecular-state axis (repository refit versus stored reference) | [`src/06_axis_pipeline/run_axis_pipeline.py`](src/06_axis_pipeline/run_axis_pipeline.py) |
| Global-VST sensitivity axis + 100 permutations (P = 0.0099) | [`src/06b_axis_sensitivity/`](src/06b_axis_sensitivity/) |
| 12-gene parent panel + 500 permutations (strict exceedance P = 0.010, inclusive sensitivity analysis with one floating-point step of tolerance, P = 0.016) | [`src/07_panel/`](src/07_panel/) |
| Locked six-gene panel (LRP1, SIGLEC14, EGR1, HLA-DRB1, IRS2, ADAMTSL4) | [`src/07_panel/panel_lib.py`](src/07_panel/panel_lib.py) + locked manifest |
| Frozen projection of 50 iRBD samples | [`src/08_projection/project_irbd.py`](src/08_projection/project_irbd.py) |
| Longitudinal axis and programme change (16 pairs) | [`src/09_longitudinal/`](src/09_longitudinal/) |
| Clinical associations (Supplementary Table 13) | [Clinical scripts and test families](REPRODUCIBILITY.md#longitudinal-and-clinical-results) |
| Single-cell localisation, regulons, deconvolution | [`src/11_singlecell/`](src/11_singlecell/), [`src/12_regulons/`](src/12_regulons/), [`src/10_deconvolution/`](src/10_deconvolution/) |

## Interpreting the analyses

- **Axis development.** The 40 HC and PD participants form the development cohort. The reconstructed pipeline fits preprocessing within each outer training set and applies it to held-out and iRBD samples. Inner folds share the outer training set’s preprocessing, including diagnosis-dependent nuisance adjustment. The inner validation folds are therefore not fully isolated.
- **Sensitivity analysis.** The global variance-stabilising transformation (VST) uses all 90 samples. Its 100 permutations apply only to this sensitivity analysis.
- **Panel selection.** The 500 permutations evaluate the 12-gene parent panel. The six-gene panel uses a separate reconstructed scoring procedure with cohort-specific standardisation and fixed signs.
- **Direct classification.** The [HC versus iRBD classifier](src/06_axis_pipeline/classifier_taskspecific_n34.py) addresses a separate question from projection onto the HC–PD axis.

## Reading the verification files

The [manifest](verification/verification_manifest.tsv) lists the reference results, comparison criteria and outcomes. [Individual checks](verification/verification_results.tsv) also cover alternative model fits. See the [baseline DE verification log](verification/logs/verify_de_original.log) for the 198-gene result.

Archived out-of-fold predictions for 40 participants across five repeats gave an HC–PD AUC of 0.82–0.87 and Cliff’s δ of 0.64–0.74 for the confirmatory axis. The repository refit is a separate reconstruction.

**Figure 1C** reports two Spearman correlations.

- **Left, preprocessing.** Confirmatory and stored axis positions were compared across 200 participant–repeat observations (ρ = 0.92). The stored analysis used a label-blind variance-stabilising transformation across all 90 profiles for variance filtering.
- **Right, model choice.** Elastic-net and linear SVM scores were compared across 40 participants using each participant’s median score across repeats (ρ = 0.961).

**Supplementary Table 9** reports changes on the stored axis, including one reconstructed projection. Programme–axis correlations use a separate reconstructed scale.

Across the 16 pairs, the correlation between **Stored axis Δ** and the sampling interval was ρ = −0.16 (P = 0.55). The reconstructed changes gave ρ = −0.21 (P = 0.42).

The [parent-panel permutation check](verification/verify_panel_derivation.py) reports both conventions because three stored null statistics are indistinguishable from the observed value within numerical precision.

The optional `verification/verify_reruns.py` compares selected private outputs. Set `RBD_Q1_ARCHIVE`, `RBD_AXIS_ARCHIVE` and `RBD_SCORE_FILE` to the study archive directory, axis archive directory and analysis score CSV, respectively. Supply the regenerated directory with `--regen`. New checks go to `outputs/verification_results.tsv`.

## Controlled inputs

Participant-level data are excluded from this repository. For authorised use, set `RBD_DATA_DIR` (default `data/original/`) and `RBD_OUT_DIR` (default `outputs/`) to private directories. The workflow reads configuration from `RBD_CONFIG_DIR` (default `config/`) and uses `RSCRIPT` (default `Rscript`) for R stages.

The analyses start from gene counts. See the [upstream protocol](docs/upstream_preprocessing.md) for FASTQ processing and the [reproducibility guide](REPRODUCIBILITY.md) for the inputs and verification status of each analysis.

### Core input files

```
data/original/
  counts_combined_raw.csv          # 12.6 MB, genes x 90 samples, raw counts
  metadata_combined_clean.csv      # 92 source rows; restricted to 90 internally
  cross_sectional_n34.csv
  longitudinal_pairs_n16.csv
  gene_sets/locked_signatures.csv  # frozen programme signatures (controlled input; see config/gene_sets/README.md)
  gene_sets/msigdb_hallmark_reactome.gmt
```

For panel selection, set `RBD_PANEL_DIR` to the directory containing `full_gene_annotation.csv`. Use `python run_analysis.py --mode full` for the configured stages. The [manuscript map](docs/manuscript_code_map.md) identifies separate analyses and archive checks.

## Separate analyses and controlled inputs

The orchestrator uses the 74-participant frame for cross-sectional DE (34 index iRBD samples). Run the 71-baseline analysis separately for the reported PD versus HC result (198 genes). From the repository root, set `RBD_DATA_DIR` to the controlled folder containing `counts_combined_raw.csv`, `metadata_combined_clean.csv` and `metadata_baseline_only.csv`. The script also runs the outlier sensitivity analysis. To complete the script, set `RBD_DROP_SAMPLES` privately to the two exact baseline sample IDs separated by a comma.

```bash
RBD_OUT_DIR=outputs/original_de Rscript src/02_differential_expression/deseq2_original_71baseline.R
```

The longitudinal archive scripts also require private mappings via `RBD_ID_PREFIX`, `RBD_SPECIAL_CASE_ID` and `RBD_CONVERTERS`. Keep participant-level outputs, logs and local configuration outside version control. The synthetic demo runs without those mappings.

## Licence

The original analysis code developed at Pavol Jozef Šafárik University in Košice (UPJŠ), Slovakia, is licensed under the [GNU General Public License, version 3 only](LICENSE) (`GPL-3.0-only`). This covers the project's own code in `run_analysis.py`, `src/`, `verification/` and `data/synthetic/generate_synthetic.py`. The software is provided without warranty as detailed in the licence.

Third-party code, dependencies and external gene sets retain their respective terms. This software licence does not grant access to participant data or license the manuscript, figures, documentation, logs, result tables or synthetic data files.

## Citation

[Artimovič, Peter](https://orcid.org/0000-0003-4506-5425). *iRBD-PD-molecular-axis: whole-blood transcriptomic analyses in Parkinson's disease and isolated REM sleep behaviour disorder* (version 1.0.0) [Software]. Zenodo. [https://doi.org/10.5281/zenodo.25619352](https://doi.org/10.5281/zenodo.25619352). See [CITATION.cff](CITATION.cff) for software citation metadata.
