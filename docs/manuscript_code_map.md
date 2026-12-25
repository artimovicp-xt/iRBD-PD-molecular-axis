# Manuscript-to-code map

See [code provenance](../PROVENANCE.md) for implementation sources and [reproducibility](../REPRODUCIBILITY.md) for the scope of each comparison.

## Main figures

The links below point to analyses and checks underlying the figures. The repository includes a separate plotting script for Figure 4.

| Figure | What to compare | Code and evidence |
|---|---|---|
| 1 · Reference axis | Panel C compares preprocessing across 200 observations (ρ = 0.92) and model choice across 40 participants (ρ = 0.961). | [Cohort](../src/01_cohort/build_cohort.py) · [Axis reconstruction](../src/06_axis_pipeline/run_axis_pipeline.py) · [Archived estimates](../REPRODUCIBILITY.md#molecular-axis-and-projection) |
| 2 · Transcriptional programmes | Programme scores, PD versus HC enrichment and module correlations with the stored axis | [Scoring](../src/05_programmes/score_programmes.py) · [Enrichment checks](../verification/verify_fgsea_ranking.py) · [Module correlations](../verification/verify_wgcna_module_axis.R) |
| 3 · Cellular context | Monocyte estimates and activated-monocyte scores. Panels C and D correspond to Supplementary Tables 7 and 8. | [Deconvolution](../src/10_deconvolution/run_deconvolution.R) · [Localisation](../src/11_singlecell/localisation_tests.py) · [Within-network adjustment](../verification/realign_regulons.py) |
| 4 · Paired observations | The stored axis increased in 11/16 (P = 0.159) and the PD programme in 13/16 (adjusted P = 0.038). | [Paired tests](../src/09_longitudinal/paired_tests.py) · [Figure script](../src/14_figures/02_rebuild_figure4.py) · [Score definitions](../REPRODUCIBILITY.md#longitudinal-and-clinical-results) |
| 5 · Compact panel | Six genes met the criteria in 10 of 15 qualifying folds, seven in four and eight in one. Panel B uses qualifying folds. Panel C shows a descriptive reference of 1,000 random 12-gene panels across all 25 folds. Panel D shows fitted HC and PD scores and 34 iRBD index projections. | [Selection checks](../verification/verify_panel_derivation.py) · [Panel code](../src/07_panel/panel_lib.py) · [Scoring and permutation inference](../REPRODUCIBILITY.md#gene-panels) |

## Cohort and inputs

| Manuscript element | Code | Provenance | Notes |
|---|---|---|---|
| Cohort definition (20 HC, 20 PD development; 34 iRBD index, 16 follow-up; 74 participants, 90 samples) | `src/01_cohort/build_cohort.py` (+ archived `01_reconcile_cohort.py`) | reconstructed + archived | 2 QC-excluded iRBD baselines absent from controlled counts |
| Upstream FASTQ-to-counts | `docs/upstream_preprocessing.md` | documented | original commands not archived; the controlled count matrix is the entry point |

## Differential expression

| Manuscript element | Code | Provenance | Notes |
|---|---|---|---|
| Supplementary Table 2, PD vs HC (71 baseline samples). The same script also evaluates baseline iRBD vs HC and PD vs iRBD. | `src/02_differential_expression/deseq2_original_71baseline.R` | restored | verified exact reproduction from the controlled counts: 198/18/90 FDR membership identical, baseMean bit-identical, padj max rel. diff 5.5e-11 (DESeq2 1.46.0, `results(alpha = 0.05)`, apeglm; see `verification/verify_de_original.R`) |
| PD vs HC contrast on the 74-participant cross-sectional frame | `src/02_differential_expression/deseq2_primary.R` | reconstructed | sensitivity frame of the molecular-state workflow (14,343-gene prefilter, default alpha); separate from the archived `01_de/` tables |
| Supplementary Table 2, iRBD vs HC (34 iRBD index samples) | `src/02_differential_expression/deseq2_primary.R` | Reconstructed | All 111 genes and directions matched. Biotypes resolved for 55 genes, including 30 protein-coding genes. |
| Age and sex adjustment for iRBD vs HC | `src/02_differential_expression/deseq2_n34_agesex.R` | Archived | Five genes met the FDR threshold, including two protein-coding genes. None overlapped the 111 primary hits or the two archived sensitivity hits. |

## Programme scores and molecular axis

Archived out-of-fold predictions for 40 participants across five repeats gave an HC–PD AUC of 0.82–0.87 and Cliff’s δ of 0.64–0.74 for the confirmatory axis. The repository refit is a separate reconstruction.

**Figure 1C** reports two Spearman correlations.

- **Left, preprocessing.** Confirmatory and stored axis positions were compared across 200 participant–repeat observations (ρ = 0.92). The stored analysis used a label-blind variance-stabilising transformation across all 90 profiles for variance filtering.
- **Right, model choice.** Elastic-net and linear SVM scores were compared across 40 participants using each participant’s median score across repeats (ρ = 0.961).

**Supplementary Table 9** reports changes on the stored axis, including one reconstructed projection. Programme–axis correlations use a separate reconstructed scale.

| Manuscript element | Code | Provenance | Notes |
|---|---|---|---|
| 9 frozen programme signatures | `data/original/gene_sets/locked_signatures.csv` (not shipped) | archived data | md5 8a5a60cfab807e9bb49642dfeb7f399c |
| Per-sample programme scores | `src/05_programmes/score_programmes.py` | reconstructed | log2CPM+1, oriented mean; verified via archived scoring chain |
| Primary fold-projectable axis (5x5 nested CV, 6 representations, EN logit primary) | `src/06_axis_pipeline/run_axis_pipeline.py` | reconstructed | Outer training sets determine preprocessing and anchors. Inner folds share preprocessing. |
| Global-VST variant and its 100-permutation null | `src/06b_axis_sensitivity/run_axis_sensitivity.py` | reconstructed | Sensitivity analysis only |
| Direct HC-vs-iRBD task-specific classifier | `src/06_axis_pipeline/classifier_taskspecific_n34.py` | Archived | Separate analysis. |

## Panels

| Manuscript element | Code | Provenance | Notes |
|---|---|---|---|
| 12-gene parent panel + 500 Freedman-Lane permutations + 2x1000 random-panel nulls | `src/07_panel/` (archived panel_lib + selection_core) | archived library | Selection decisions checked from archived records |
| Six-gene locked panel (LRP1, SIGLEC14, EGR1, ADAMTSL4, HLA-DRB1, IRS2) and post-lock scoring chain | `src/07_panel/run_panel_selection.py` | reconstructed driver + archived library | derivation verified by deterministic replay of the archived per-fold selection/exclusion/redundancy/qualification records (15/25 qualifying folds, conditional fidelity rho = 0.70, final all-40 lock; see `verification/verify_panel_derivation.py`); replay is a recalculation of archived decisions, not a refit — the s03 stage driver remains unarchived |

## Projection and longitudinal

| Manuscript element | Code | Provenance | Notes |
|---|---|---|---|
| Frozen-model iRBD projection (50 samples) | `src/08_projection/project_irbd.py` | reconstructed | frozen training objects; nuisance never refit on iRBD |
| Longitudinal changes (16 pairs) | `src/09_longitudinal/paired_tests.py` | Reconstructed | Exact two-sided Wilcoxon tests on archived changes. Reconstructed axis changes are reported separately. |

## Biological validation

| Manuscript element | Code | Provenance | Notes |
|---|---|---|---|
| Hallmark and Reactome enrichment | `src/03_pathway/run_fgsea.R` | Reconstructed | Ranking verified. The MSigDB 2024.1.Hs rerun partially reproduced enrichment scores (ρ = 0.990). See [gene sets](../config/gene_sets/README.md). |
| WGCNA modules, module-trait and module-axis associations, preservation | `src/04_wgcna/run_wgcna.R` | Reconstructed network and archived results | module assignments, eigengenes, preservation and enrichment tables are archived originals; module–axis associations verified exactly from archived eigengenes (`verification/verify_wgcna_module_axis.R`, max abs rho diff 2.2e-16); network topology and module membership are not independently reproduced |
| Deconvolution | `src/10_deconvolution/run_deconvolution.R` | Partial reconstruction | Arm-level values unavailable for comparison. |
| Supplementary Table 7 | `src/11_singlecell/localisation_tests.py` | Reconstructed | [Dataset A](dataset_accessions.md). Supplementary Table 7 uses eight signatures across six populations. All 48 nominal and BH-adjusted P values matched when recomputed from archived donor scores (minimum adjusted P = 0.228, none significant). Raw single-cell processing was not repeated. |
| Exploratory six-gene check across eight cell types | `src/11_singlecell/panel6_gene_localisation.py` | Reconstructed | Separate from Table 7. |
| Supplementary Table 8, CollecTRI and DoRothEA | `src/12_regulons/regulon_screen.py` | archived | Requires the controlled brain2025 H5AD file. [Verify adjusted P values](../verification/realign_regulons.py) within each network before interpreting individual rows. |
| pySCENIC regulons (pruning, AUCell, stability) | `src/12_regulons/scenic_prune_aucell.py` | archived | needs GRNBoost2 adjacency intermediates (regenerable) + cisTarget resources (fetched separately) |

## Clinical and figures

| Manuscript element | Code | Provenance | Notes |
|---|---|---|---|
| Supplementary Table 13 | [Clinical scripts](../src/13_clinical/) | Archived results | Four measures × two outcomes. Neither script directly generates the [reported BH family](../REPRODUCIBILITY.md#longitudinal-and-clinical-results). |
| Figure 4 rebuild (T0/T1 trajectory) | `src/14_figures/02_rebuild_figure4.py` | Archived | Requires controlled inputs. |
