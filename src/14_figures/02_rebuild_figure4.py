#!/usr/bin/env python3
# Archived paths refer to the controlled study environment. Adapt locally before use.
"""02_rebuild_figure4.py — Rebuild Figure 4 (A/B on the definitive T0/T1 design).

Panels A/B are rebuilt from archived frozen scores:
  - iRBD axis values = per-sample median across the 25 elastic-net fold-models
    (5 repeats x 5 folds; rbd_projection_all_fits.csv), verified identical to the
    frozen axis_position_iRBD_median25 column of analysis_scores.csv.
  - HC/PD values = median out-of-fold elastic-net axis positions per subject
    (oof_positions_v90.csv).
  - T0 = 34 index samples; T1 = 16 second samples; 3 post-conversion T1 marked.

Panels C/D are regenerated from the same frozen paired scores with a hard
verification gate against the archived statistics (11/16, median +0.129, p=0.159;
13/16, p=0.0042, BH 0.038; eight programme-axis rho 0.53-0.71). No new models,
no new tests.

Inputs (read-only):
  /mnt/results/q1_paper/08_clinical_update/tables/analysis_scores.csv
  /mnt/results/q1_paper/08_clinical_update/tables/longitudinal_pairs_n16.csv
  /mnt/results/outputs/pd_molecular_axis/scores/rbd_projection_all_fits.csv
  /mnt/results/outputs/pd_molecular_axis/scores/oof_positions_v90.csv
  /mnt/results/q1_paper/manuscript_final_draft/03_supplementary_tables.xlsx (S9d)

Output: ../figures/Figure_4_revised_T0T1.{png,svg}

Dependencies: pandas, numpy, scipy, matplotlib. Deterministic; no random seeds.
"""
import os
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

matplotlib.rcParams['font.family'] = ['Liberation Sans', 'Arimo', 'DejaVu Sans']
matplotlib.rcParams['svg.fonttype'] = 'none'

BASE = '/mnt/results/q1_paper/10_submission_final'
FIGS = f'{BASE}/figures'
os.makedirs(FIGS, exist_ok=True)

C_HC, C_PD, C_T0, C_T1 = '#4C72B0', '#C44E52', '#55A868', '#CC79A7'
C_CONV = '#DD8452'

sc = pd.read_csv('/mnt/results/q1_paper/08_clinical_update/tables/analysis_scores.csv',
                 index_col=0)
lp = pd.read_csv('/mnt/results/q1_paper/08_clinical_update/tables/longitudinal_pairs_n16.csv')
rec = pd.read_csv(f'{BASE}/tables/sample_reconciliation.csv')
pr = pd.read_csv('/mnt/results/outputs/pd_molecular_axis/scores/rbd_projection_all_fits.csv')
oof = pd.read_csv('/mnt/results/outputs/pd_molecular_axis/scores/oof_positions_v90.csv')

t0 = rec.loc[rec.analytical_class == 'T0_index', 'sample_id'].tolist()
t1 = rec.loc[rec.analytical_class == 'T1_second', 'sample_id'].tolist()
conv_t1 = rec.loc[(rec.analytical_class == 'T1_second') & rec.post_conversion,
                  'sample_id'].tolist()
assert len(t0) == 34 and len(t1) == 16 and len(conv_t1) == 3

# ---- iRBD fold-model medians (verify against frozen median25) ----
en = pr[pr.representation == 'elastic_net_logit']
med = en.groupby('subject').axis_position.median()
lo = en.groupby('subject').axis_position.quantile(0.025)
hi = en.groupby('subject').axis_position.quantile(0.975)
assert (sc.loc[med.index, 'axis_position_iRBD_median25'] - med).abs().max() < 1e-9, \
    'fold medians deviate from frozen axis_position_iRBD_median25'

# ---- HC/PD out-of-fold medians ----
en_oof = oof[oof.representation == 'elastic_net_logit']
hc_pd = en_oof.groupby('subject').axis_position.median()
hc_vals = hc_pd[en_oof.groupby('subject').group.first().eq('HC')]
pd_vals = hc_pd[en_oof.groupby('subject').group.first().eq('PD')]
assert len(hc_vals) == 20 and len(pd_vals) == 20

# ---- verification gate for panels C/D (frozen statistics) ----
axd = lp.axis_delta_stored.dropna()
assert (axd > 0).sum() == 11 and round(axd.median(), 3) == 0.129
assert round(stats.wilcoxon(axd).pvalue, 3) == 0.159
progd = lp.PD_molecular_state_delta.dropna()
assert (progd > 0).sum() == 13
assert round(stats.wilcoxon(progd).pvalue, 4) == 0.0042
s9d = pd.read_excel('/mnt/results/q1_paper/manuscript_final_draft/03_supplementary_tables.xlsx',
                    sheet_name='S9d_programme_spearman').dropna()
s9d = s9d[s9d.programme != 'PD_molecular_state']
assert len(s9d) == 8 and s9d.spearman_rho.between(0.52, 0.72).all()
print('verification gate passed: panels C/D statistics match frozen values')

prog_label = {'TNF_NFkB_inflammatory': 'TNF/NF-\u03baB inflammatory',
              'cytoskeleton': 'Cytoskeleton',
              'activated_monocyte_identity': 'Activated monocyte identity',
              'RHO_RAC_GTPase': 'RHO/RAC GTPase',
              'innate_myeloid': 'Innate myeloid',
              'antigen_presentation': 'Antigen presentation',
              'IFN_alpha': 'IFN-\u03b1', 'IFN_gamma': 'IFN-\u03b3'}

fig = plt.figure(figsize=(20.48, 11.52))
gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.30, wspace=0.18,
                       left=0.06, right=0.985, top=0.92, bottom=0.07)

# ---------------------------------------------------------------- Panel A
axA = fig.add_subplot(gs[0, 0])
bins = np.linspace(-2.2, 2.2, 33)
axA.hist(hc_vals, bins=bins, color=C_HC, alpha=0.45, density=True)
axA.hist(pd_vals, bins=bins, color=C_PD, alpha=0.45, density=True)
for vals, c in [(med[t0], C_T0), (med[t1], C_T1)]:
    axA.hist(vals, bins=bins, histtype='step', color=c, lw=2.2, density=True)
axA.set_xlabel('PD-associated molecular-state axis position', fontsize=13)
axA.set_ylabel('Density', fontsize=13)
axA.tick_params(labelsize=11)
axA.spines[['top', 'right']].set_visible(False)
axA.set_title('A', loc='left', fontsize=16, fontweight='bold')
axA.legend(handles=[
    plt.Rectangle((0, 0), 1, 1, fc=C_HC, alpha=0.45, label='HC (out-of-fold, n=20)'),
    plt.Rectangle((0, 0), 1, 1, fc=C_PD, alpha=0.45, label='Manifest PD (out-of-fold, n=20)'),
    plt.Line2D([], [], color=C_T0, lw=2.2, label='iRBD index sample, T0 (projected, n=34)'),
    plt.Line2D([], [], color=C_T1, lw=2.2,
               label='iRBD second sample, T1 (projected, n=16; 3 post-conversion)')],
    fontsize=10.5, frameon=False, loc='upper left')

# ---------------------------------------------------------------- Panel B
axB = fig.add_subplot(gs[0, 1])
order = med[list(t0) + list(t1)].sort_values().index.tolist()
ys = np.arange(len(order))
for y, s in zip(ys, order):
    is_t1 = s in set(t1)
    c = C_T1 if is_t1 else C_T0
    axB.plot([lo[s], hi[s]], [y, y], color=c, lw=1.6, alpha=0.75, zorder=2)
    if s in set(conv_t1):
        axB.plot(med[s], y, 'D', color=C_CONV, mec='black', mew=1.1, ms=8, zorder=4)
    else:
        axB.plot(med[s], y, 'o', color=c, ms=7, zorder=3)
axB.set_yticks([0, len(order) - 1])
axB.set_yticklabels(['', ''])
axB.set_xlabel('PD-associated molecular-state axis position '
               '(median across 25 fold-models; 2.5th\u201397.5th percentile)',
               fontsize=13)
axB.set_ylabel('Individual iRBD samples, sorted', fontsize=13)
axB.tick_params(labelsize=11)
axB.spines[['top', 'right']].set_visible(False)
axB.set_title('B', loc='left', fontsize=16, fontweight='bold')
axB.legend(handles=[
    plt.Line2D([], [], marker='o', color=C_T0, ms=7, ls='',
               label='Index sample (T0, n=34)'),
    plt.Line2D([], [], marker='o', color=C_T1, ms=7, ls='',
               label='Second sample (T1, n=16)'),
    plt.Line2D([], [], marker='D', color=C_CONV, mec='black', ms=8, ls='',
               label='T1 collected after phenoconversion (n=3)')],
    fontsize=10.5, frameon=False, loc='lower right')

# ---------------------------------------------------------------- Panel C
axC = fig.add_subplot(gs[1, 0])
for _, r in lp.iterrows():
    conv = bool(r.is_converter)
    c = C_CONV if conv else C_T0
    axC.plot([0, 1], [r.axis_bl, r.axis_fu],
             color=c, lw=2.0 if conv else 1.4,
             alpha=0.95 if conv else 0.6, marker='o', ms=6, zorder=3)
axC.set_xticks([0, 1])
axC.set_xticklabels(['T0 (index sample)', 'T1 (second sample)'], fontsize=12)
axC.set_xlim(-0.15, 1.15)
axC.set_ylabel('Primary axis position (stored)', fontsize=13)
axC.tick_params(labelsize=11)
axC.spines[['top', 'right']].set_visible(False)
axC.set_title('C', loc='left', fontsize=16, fontweight='bold')
axC.text(0.03, 0.97, '11/16 increased\nmedian \u0394 = +0.129\np = 0.159',
         transform=axC.transAxes, fontsize=11.5, va='top',
         bbox=dict(fc='white', ec='none', alpha=0.75, pad=1.5))
axC.legend(handles=[
    plt.Line2D([], [], color=C_T0, marker='o', lw=1.4, label='iRBD (non-converter)'),
    plt.Line2D([], [], color=C_CONV, marker='o', lw=2.0, label='Phenoconverted to PD')],
    fontsize=10.5, frameon=False, loc='lower right')

# ---------------------------------------------------------------- Panel D
gsD = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 1], wspace=0.30)
axD1 = fig.add_subplot(gsD[0])
sd = s9d.sort_values('spearman_rho')
names = [prog_label[p] for p in sd.programme]
axD1.barh(names, sd.spearman_rho, color=C_T0, alpha=0.85)
for y, v in enumerate(sd.spearman_rho):
    axD1.text(v + 0.008, y, f'{v:.2f}', va='center', fontsize=10)
axD1.set_xlabel('Spearman \u03c1 (\u0394programme vs \u0394axis)', fontsize=12.5)
axD1.set_xlim(0, 0.85)
axD1.tick_params(labelsize=10.5)
axD1.spines[['top', 'right']].set_visible(False)
axD1.set_title('D', loc='left', fontsize=16, fontweight='bold')

axD2 = fig.add_subplot(gsD[1])
# absolute programme T0/T1 values from the frozen per-sample scores
prog_bl = sc.loc[lp.bl_sid, 'PD_molecular_state'].to_numpy()
prog_fu = sc.loc[lp.fu_sid, 'PD_molecular_state'].to_numpy()
assert np.allclose(prog_fu - prog_bl, lp.PD_molecular_state_delta.to_numpy(), atol=1e-9)
for i, (_, r) in enumerate(lp.iterrows()):
    conv = bool(r.is_converter)
    c = C_CONV if conv else C_T0
    axD2.plot([0, 1], [prog_bl[i], prog_fu[i]],
              color=c, lw=2.0 if conv else 1.4,
              alpha=0.95 if conv else 0.6, marker='o', ms=6, zorder=3)
axD2.set_xticks([0, 1])
axD2.set_xticklabels(['T0 (index sample)', 'T1 (second sample)'], fontsize=12)
axD2.set_xlim(-0.15, 1.15)
axD2.set_ylabel('PD molecular-state programme', fontsize=13)
axD2.tick_params(labelsize=11)
axD2.spines[['top', 'right']].set_visible(False)
axD2.text(0.03, 0.97, '13/16 increased\nWilcoxon p = 0.0042\nBH p = 0.038\n(9-programme family)',
          transform=axD2.transAxes, fontsize=11, va='top',
          bbox=dict(fc='white', ec='none', alpha=0.75, pad=1.5))

fig.savefig(f'{FIGS}/Figure_4_revised_T0T1.png', dpi=300)
fig.savefig(f'{FIGS}/Figure_4_revised_T0T1.svg')
print('saved Figure_4_revised_T0T1.png / .svg')
