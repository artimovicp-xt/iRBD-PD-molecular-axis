# External datasets

## Single-cell analyses

| Dataset | Material | Study use |
|---|---|---|
| A · [Zenodo 14372434](https://zenodo.org/records/14372434) | 78,876 peripheral blood mononuclear cells from 24 donors (14 PD, 10 HC) | Donor-level pseudobulk localisation of eight signatures across six populations (Table 7), with separate myeloid-state and abundance analyses. |
| B · [GSE223138](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE223138) | Six donors (two HC, two early PD, two advanced PD) | Directional comparison of signatures and regulons without inferential testing. |

Dataset A comes from [Moquin-Beaudry et al., Brain (2025)](https://doi.org/10.1093/brain/awaf066). The analysis used `scPD_AllCells_Annotated.rds`. Raw reads are associated with [PRJNA1145007](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1145007) and SRP525054.

## Archived whole-blood comparisons

The archived summaries refer to eight genes. Their relationship to the locked six-gene panel is unverified. These results therefore describe the archived comparisons only.

| Dataset | Study subset | Archived result |
|---|---|---|
| [GSE72267](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE72267) · microarray | 40 PD, 19 HC | Seven of eight genes mapped. LATS2 lacked a probe. AUC 0.697, P = 0.0072. |
| [GSE165082](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165082) · bulk RNA sequencing | 12 PD, 14 HC | All eight directions agreed. The cohort-standardised composite score showed no significant difference (P = 0.82). |

Run `python src/11_singlecell/localisation_tests.py --scores brain2025_signature_scores.csv --out table7.csv` with Dataset A donor scores. Required columns are `donor,group,cell_type,signature,score,n_cells` with group PD or CTRL. Full mode expects `external/brain2025_signature_scores.csv` under the data directory. The six-gene check is separate. Whole-blood series cannot substitute for single-cell data.
