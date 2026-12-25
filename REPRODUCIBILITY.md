# Reproducing the study analyses

Use the [README](README.md#requirements) to run the synthetic example and [the code provenance guide](PROVENANCE.md) to identify the implementation behind each result. The [verification manifest](verification/verification_manifest.tsv) records the inputs, comparison criteria and outcomes. The [individual checks](verification/verification_results.tsv) also include comparisons with alternative model fits.

## Running the workflow

- **Synthetic example.** Run `python run_analysis.py --mode demo --stages cohort` from the repository root. Expect 90 synthetic samples from 74 participants. Omit `--stages cohort` to exercise the configured workflow. Restricted stages may skip calculations.
- **Study analyses.** Full mode requires [controlled inputs](README.md#controlled-inputs), including counts, cleaned metadata and curated cohort tables. The [71-sample baseline analysis](README.md#separate-analyses-and-controlled-inputs) runs separately. The [upstream protocol](docs/upstream_preprocessing.md) describes how the counts were generated.
- **Environment.** The [Conda specification](environment/environment.yml) targets Python 3.11 and R 4.4. The [R package inventory](environment/renv.lock) lists selected versions. Additional reference files and packages depend on the analysis.

## Reading the verification record

Read each outcome alongside its reproduction mode. A passing check applies to the specified result and tolerance. For example, recalculating a correlation from archived eigengenes verifies that association without testing how the network was built.

| Classification | Evidence |
|---|---|
| Exact reproduction | Recalculation from study inputs matched the specified outputs to numerical precision. |
| Verified from archived intermediates | A statistic or decision was recovered from saved scores, fitted objects or intermediate tables. |
| Partial reproduction | Some comparisons matched while others differed or exceeded tolerance. |
| Internal consistency only | Relationships within an archived table were checked. |
| Documented reconstruction | Code implements the recorded method where the original implementation was unavailable. |
| Not independently reproduced | The complete calculation was not repeated successfully from its inputs. |
| Unresolved | Available evidence does not establish a source or explain a difference. |

The manifest also records software tests and design properties. A successful demonstration checks execution. A historically confirmed result uses the archived inputs identified in that row.

## Cohorts and differential expression

The 74 participants contributed 74 index and 16 follow-up samples. Three raw timepoint flags differ from the curated assignments. The curated tables define the 34 iRBD index samples and 16 longitudinal pairs.

| Analysis | Comparison with reference results |
|---|---|
| Baseline, 71 samples | PD versus HC yielded 198 genes at FDR < 0.05 (174 up, 24 down, 176 protein-coding). The iRBD versus HC and PD versus iRBD contrasts yielded 18 and 90 genes respectively. |
| Index, 74 participants | All 111 iRBD versus HC genes and their directions matched (23 up, 88 down). The alternative 200-gene PD versus HC result used this larger cohort, prefiltering and default alpha. |

The [baseline check](verification/verify_de_original.R) used DESeq2 1.46.0, `~ source_dataset + group` and `results(alpha = 0.05)`. Gene membership and base means matched exactly. The largest relative difference in adjusted P values was 5.5 × 10⁻¹¹. These checks do not establish equivalence of shrunken fold changes. The helper uses `data/original`, `data/original/01_de` and `outputs/original_de` by default. Use a new output directory for a fresh run.

Among the 111 index results, 68 had gene symbols and 55 had biotypes. The latter comprised 30 protein-coding genes, 14 pseudogenes, 10 ncRNAs and one snRNA. The other 56 biotypes were unresolved. All 30 protein-coding genes had symbols.

After adjustment for age and sex, none of the 111 genes retained significance. The adjusted fit yielded five different genes, including two protein-coding genes (IFNK and SVEP1). These five also differed from the two hits in the archived sensitivity comparison.

## Pathways and co-expression

For the Python check, set `RBD_Q1_ARCHIVE` and `RBD_AXIS_ARCHIVE` to the controlled archive roots. Run `python verification/verify_fgsea_ranking.py --help` for alternative paths. The optional third positional argument is a DE table with Ensembl IDs in `gene_id`. Use `--evidence` to supply a CSV with `gene_id` and `symbol` columns.

**Pathway enrichment.** Supplementary Table S3 matches the archived fgsea tables. The R rerun ranks genes by the archived DESeq2 statistic. The [Python check](verification/verify_fgsea_ranking.py) compares pathway counts, enrichment scores for two pathways and the direction of their leading-edge genes. With an optional rerun CSV it also checks symbol coverage, which depends on the supplied gene mapping. The [MSigDB 2024.1.Hs rerun](verification/verify_fgsea_rerun_2024_1.R) retained 1,393 sets after size filtering versus 1,488 in the archive. Across matched sets, Spearman ρ for normalised enrichment scores was 0.990, the median absolute difference was 0.012 and median leading-edge Jaccard similarity was 1.0. Reproduction was partial. The [original Reactome release](PROVENANCE.md#reference-materials) remains unresolved and fgseaMultilevel P values vary with random sampling.

**WGCNA.** The [module–axis check](verification/verify_wgcna_module_axis.R) recovered all 11 correlations from archived eigengenes and axis scores to numerical precision. The strongest correlation in a reconstructed network was 0.680 versus 0.726 in the archive. Network topology and module membership were not independently reproduced. Preservation statistics cannot be matched module by module across builds.

## Molecular axis and projection

Archived out-of-fold predictions for 40 participants across five repeats gave an HC–PD AUC of 0.82–0.87 and Cliff’s δ of 0.64–0.74 for the confirmatory axis. The repository refit is a separate reconstruction.

**Figure 1C** reports two Spearman correlations.

- **Left, preprocessing.** Confirmatory and stored axis positions were compared across 200 participant–repeat observations (ρ = 0.92). The stored analysis used a label-blind variance-stabilising transformation across all 90 profiles for variance filtering.
- **Right, model choice.** Elastic-net and linear SVM scores were compared across 40 participants using each participant’s median score across repeats (ρ = 0.961).

**Supplementary Table 9** reports changes on the stored axis, including one reconstructed projection. Programme–axis correlations use a separate reconstructed scale.

The development cohort comprised 20 HC and 20 PD participants. The reconstructed pipeline used five repeats of five outer folds. Gene eligibility, variance filtering, normalisation references, nuisance coefficients, scaling and model fitting used the outer training samples. Training predictions defined the anchors. Inner folds reused outer-training preprocessing, including diagnosis-dependent nuisance adjustment, so inner validation was not fully isolated. The [seven behavioural tests](verification/axis_leakage_tests.py) assess separation from held-out samples.

| Comparison | Result |
|---|---|
| Primary axis versus archived scores | Spearman ρ = 0.9722. The median absolute difference of 0.2712 axis units exceeded the 0.25 tolerance, giving partial reproduction. |
| Reconstructed out-of-fold discrimination | AUC ranged from 0.870 to 0.905 across repeats (pooled 0.900). Cliff’s δ ranged from +0.74 to +0.81 (pooled +0.80). |
| Projection of 50 iRBD samples | Applying frozen training models without refitting on iRBD yielded ρ = 0.9759 and a median absolute difference of 0.0429. Both criteria were met. |
| Archived iRBD index scores | The 34 index samples had a median of 0.1711 and a range of −0.892 to 0.939. |

The archived VST-71 consensus of 0.746 met the 0.70 threshold. The VST-90 value of 0.694 fell below it and could not be regenerated. The reconstructed primary pipeline yielded 0.792.

The [global-VST sensitivity analysis](src/06b_axis_sensitivity/) uses all 90 samples. The observed statistic of 0.785 and 100 archived null draws (75 valid draws and 25 degenerate draws assigned zero) give P = 1/101 = 0.0099. The full permutation run was not repeated. The reconstructed Freedman–Lane procedure uses residuals from `y ~ 1 + source + sex`, seed `777000 + perm_id` and grouping by permuted labels.

## Gene panels

The [decision replay](verification/verify_panel_derivation.py) checks archived candidate evidence, exclusions, redundancy clusters, fold selections and size criteria. Compact panels qualified in 15 of 25 folds (six genes in 10, seven in four and eight in one). Conditional out-of-fold estimates were ρ = 0.6965, Cliff’s δ = 0.597 and AUC = 0.799.

The locked six-gene membership and frozen model were verified from archived records. Independent reselection recovered five of 12 parent genes and two of six compact genes. The original selection driver was unavailable. Post-selection comparisons use the reconstructed scoring convention with cohort-specific standardisation and fixed signs. Stored and reconstructed scores are distinct.

**Permutation inference applies to the 12-gene parent panel.** Four of 500 stored null statistics exceeded the observation. Direct comparison yielded no exact ties and P = 5/501 = 0.00998. Three values stored as 0.31 differ from the observation by one floating-point step. Counting these as ties in an inclusive comparison gives P = 8/501 = 0.01597. The stored precision cannot establish equality before rounding.

## Longitudinal and clinical results

The original programme scoring chain matched the stored scores. The reconstructed scoring driver reproduced them partially. The paired comparisons below use two-sided exact Wilcoxon signed-rank tests in 16 participants.

| Score convention | Increases | Median change | P value |
|---|---:|---:|---:|
| Archived PD molecular-state programme | 13/16 | +0.8854 | 0.0042 (BH-adjusted 0.038 across nine programmes) |
| Stored reference axis | 11/16 | +0.12935 | 0.1591 |
| Reconstructed axis | 12/16 | +0.1141 | 0.1591 |

Supplementary Table 13 reports Spearman correlations of MDS-UPDRS III, MoCA, RBDSQ and log(LR total 2019) with both the axis and compact panel. Benjamini–Hochberg (BH) adjustment across these eight nominal P values gives a minimum adjusted P of 0.923. NMSS item 26 is a separate nominal analysis in men.

- [s5_clinical.py](src/13_clinical/s5_clinical.py) includes NMSS item 26 for both outcomes. Its BH adjustment covers ten tests. To check the primary table, select the eight nominal P values above and apply BH to them together.
- [build_s12_s13.py](src/13_clinical/build_s12_s13.py), the workflow’s clinical stage, tests eight variables against the stored axis alone. Its output, `s13_eight_test_family.csv`, describes a different analysis.

The clinical entry in the verification manifest records an archived comparison. Its status does not establish that either released script regenerates Table 13.

The archived Figure 4 rebuild used controlled inputs. The longitudinal analyses evaluated molecular change in paired samples. Phenoconversion prediction was outside their scope.

## Cell-level analyses

- **Single-cell localisation.** Supplementary Table 7 uses eight signatures across six populations. All 48 nominal and BH-adjusted P values matched when recomputed from archived donor scores (minimum adjusted P = 0.228, none significant). Raw single-cell processing was not repeated.
- **Regulons.** BH correction within each network gives minima of 0.3054 (DoRothEA, 2,000 tests) and 0.33796 (CollecTRI, 3,376 tests). No tests reached 0.05. Within each network, the archived file contains the correct distribution of adjusted P values, but some values are assigned to the wrong rows. The network minima are unaffected. The corrected export was checked against BH adjustment of nominal P values by network across all 5,376 rows (maximum absolute difference below 3 × 10⁻¹⁶). To realign the original controlled CSV, run [`verification/realign_regulons.py`](verification/realign_regulons.py) with the input and a new output path. Both pySCENIC AUCell tables passed internal checks. Restricted inputs precluded a full rerun.
- **Deconvolution.** Arm-level platelet values were unavailable for comparison. The reconstructed workflow was not rerun.

## Data handling

The repository includes synthetic inputs and selected [verification logs](verification/logs/). Participant-level gene counts, clinical metadata, private identifiers and fitted study objects remain outside the repository. Keep controlled outputs and local settings outside version control. The [privacy scanner](verification/privacy_audit.py) flags files for review before distribution.
