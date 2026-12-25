# Analysis code provenance

This guide identifies the source of each implementation. The [reproducibility guide](REPRODUCIBILITY.md) describes the checks performed on its outputs. The [manuscript map](docs/manuscript_code_map.md) links analyses to figures and tables.

## Archived implementations

These scripts derive from the study archive. Some copies use configurable paths or receive identifiers at runtime. The presence of an archived script does not establish that it was rerun.

| Implementation | Source and role |
|---|---|
| [`01_reconcile_cohort.py`](src/01_cohort/01_reconcile_cohort.py) | Cohort reconciliation from `10_submission_final/scripts/`. |
| [`deseq2_n34_agesex.R`](src/02_differential_expression/deseq2_n34_agesex.R) | Age- and sex-adjusted iRBD versus HC sensitivity analysis with 34 iRBD index samples. |
| [`s2_scores_ORIGINAL.py`](src/05_programmes/s2_scores_ORIGINAL.py) | Archived programme scoring chain and six-gene score reconstruction using controlled inputs. |
| [`classifier_taskspecific_n34.py`](src/06_axis_pipeline/classifier_taskspecific_n34.py) | Direct HC versus iRBD classification, separate from projection onto the HC–PD axis. |
| [`panel_lib.py`](src/07_panel/panel_lib.py) | Preprocessing and elastic-net fitting from `panel_v2/` (seed 20260915). |
| [`selection_core.py`](src/07_panel/selection_core.py) | Per-fold selection rules from `panel_v2/`. |
| [`s05_permutations.py`](src/07_panel/s05_permutations.py) | Parent-panel permutation procedure from `panel_v2/` (500 draws). |
| [`rebuild_s9_round5.release.py`](src/09_longitudinal/rebuild_s9_round5.release.py) | Supplementary Table 9 for 16 pairs, adapted from `08_clinical_update/analysis_scripts/rebuild_s9_round5.py`. |
| [`s3_s4_stats_original.release.py`](src/09_longitudinal/s3_s4_stats_original.release.py) | Longitudinal statistics adapted from `08_clinical_update/analysis_scripts/s3_s4_stats_original.py`. |
| [`regulon_screen.py`](src/12_regulons/regulon_screen.py) | CollecTRI and DoRothEA screening from `shared/`. |
| [`scenic_prune_aucell.py`](src/12_regulons/scenic_prune_aucell.py) | pySCENIC pruning and AUCell scoring from `shared/`. |
| [`s5_clinical.py`](src/13_clinical/s5_clinical.py) | Ten correlations across two outcomes, including NMSS item 26. |
| [`02_rebuild_figure4.py`](src/14_figures/02_rebuild_figure4.py) | Figure 4 trajectories from `10_submission_final/scripts/`. |

## Restored baseline analysis

The [71-sample DESeq2 workflow](src/02_differential_expression/deseq2_original_71baseline.R) combines the opening lines of `ws1_deseq2.R` preserved in the execution record with the documented study design. The complete original script was unavailable. The [comparison script](verification/verify_de_original.R) checks the restored workflow against the archived differential expression tables.

The baseline analysis includes 31 iRBD baseline samples. The separate index analysis includes the first available sample from each of 34 iRBD participants. Both include the same 20 healthy controls and 20 participants with Parkinson’s disease.

## Reconstructed implementations

The following scripts implement the recorded methods using the indicated reference outputs. The [verification manifest](verification/verification_manifest.tsv) lists comparisons and tolerances for individual outputs.

| Implementation | Source and role |
|---|---|
| [`build_cohort.py`](src/01_cohort/build_cohort.py) | Cohort definitions and curated index and paired tables, cross-checked against the reconciliation script. |
| [`deseq2_primary.R`](src/02_differential_expression/deseq2_primary.R) | Cross-sectional DESeq2 model `~ source_dataset + group` in the 74-participant index cohort. |
| [`run_fgsea.R`](src/03_pathway/run_fgsea.R) | DESeq2 Wald statistics, sets of 10–600 genes and Benjamini–Hochberg adjustment within contrast. Reference tables are `03_pathway/fgsea_*.csv`. |
| [`run_wgcna.R`](src/04_wgcna/run_wgcna.R) | Signed blockwise WGCNA on source-residualised VST data, excluding grey genes. The complete blockwise settings and fitted network were unavailable. |
| [`score_programmes.py`](src/05_programmes/score_programmes.py) | Runs the archived scoring chain with configured paths. The [demo scorer](src/05_programmes/score_programmes_demo.py) uses synthetic inputs. |
| [`representations.py`](src/06_axis_pipeline/representations.py) | Representation families and fold diagnostics. |
| [`run_axis_pipeline.py`](src/06_axis_pipeline/run_axis_pipeline.py) | Repeated cross-validation compared with `oof_positions_v90.csv` and `fold_diagnostics_v90.json`. |
| [`run_panel_selection.py`](src/07_panel/run_panel_selection.py) | Selection driver based on the archived library, fold selections and locked panel manifest. The original `s03` driver was unavailable. |
| [`project_irbd.py`](src/08_projection/project_irbd.py) | Frozen projection compared with `rbd_projection_all_fits.csv` and the per-sample median across 25 fits. |
| [`paired_tests.py`](src/09_longitudinal/paired_tests.py) | Paired tests for 16 participants. The earlier `question_a_wilcoxon.csv` covers only 15 pairs. |
| [`run_deconvolution.R`](src/10_deconvolution/run_deconvolution.R) | Deconvolution sensitivity analyses B1 and B2. Arm-level reference values were unavailable. |
| [`localisation_tests.py`](src/11_singlecell/localisation_tests.py) | Supplementary Table 7 uses eight signatures across six populations. All 48 nominal and BH-adjusted P values matched when recomputed from archived donor scores (minimum adjusted P = 0.228, none significant). Raw single-cell processing was not repeated. |
| [`build_s12_s13.py`](src/13_clinical/build_s12_s13.py) | Exploratory tests of eight variables against the stored axis. The filename is historical. See [clinical test families](REPRODUCIBILITY.md#longitudinal-and-clinical-results). |

The [global-VST sensitivity module](src/06b_axis_sensitivity/) implements the documented 90-sample transformation and permutation scheme separately from the primary axis.

## Reference materials

- [Upstream processing](docs/upstream_preprocessing.md) describes the FASTQ-to-counts protocol. The original commands and FASTQ files are unavailable in the archive. Downstream study analyses start from controlled gene counts.
- [Gene-set sources and checksums](config/gene_sets/README.md) document retrieval of the MSigDB 2024.1.Hs files. The Hallmark collection matches the original. The source release of the 1,839 original Reactome sets remains unidentified. The merged GMT was not archived.
- The archived panel code and selection tables specify a 12-gene parent panel and candidate sizes of 6, 7 and 8. An earlier methods outline listed 5, 8, 10, 15 and 20. The repository follows the implemented sizes.

## Adaptations for sharing

The baseline script validates two exact sample identifiers for the outlier analysis. The longitudinal release copies accept private configuration, omit individual diagnostic summaries from the console and retain the converter count. The workbook check uses a row iterator for the S10 diagnostic. The panel verifier checks the number of permutations and counts each near tie once.

Some standalone archived scripts retain study-specific paths. See [controlled inputs](README.md#controlled-inputs) before running them. Participant-level output tables must remain private. The verification record describes the archived analyses and controlled runs and does not imply a new participant-level run after each packaging change.
