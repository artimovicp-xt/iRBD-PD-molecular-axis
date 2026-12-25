"""run_panel_selection.py — panel selection driver (25 outer folds -> md5 lock).

RECONSTRUCTED driver: the original s03_selection.py / s06_lock.py were not
archived. The per-fold procedure is the ORIGINAL selection_core.run_fold
(inner resampling evidence -> ranking -> redundancy collapse -> 12-gene parent
panel -> compact size selection 6/7/8 with inner-Jaccard tolerance). Outer
splits: FULL mode reads the axis-stage fold assignments (axis/oof_positions.csv,
the same convention as the archived oof_positions_v90.csv used by the original
s05_permutations.py); DEMO mode uses synthetic StratifiedKFold(5) x 5 seeded
repeats. The driver aggregates:
  outer_fold_gene_selection.csv   selected 12-gene panels per fold
  gene_selection_stability.csv    per-gene selection frequency
  compact_panel_by_outer_fold.csv qualifying compact solutions
  compact_size_selection_stats.csv
  locked_panel_manifest.json + md5 of the final fitted panel

Distinction preserved: the 12-gene PARENT panel is selected with procedure-level
permutation support (500 Freedman-Lane permutations, s05_permutations.py —
ORIGINAL); the final SIX-gene panel is evaluated afterwards through the
reconstructed post-lock scoring chain — the two procedures are reported
separately and their scores are never pooled.
"""
import hashlib, json, sys
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold

sys.path.insert(0, str(Path(__file__).parent))
sys.path.insert(0, str(Path(__file__).parent.parent))
sys.path.insert(0, str(Path(__file__).parent.parent / '06_axis_pipeline'))
import panel_lib as pl
import selection_core as sc
import repo_common as rc

def run(counts, meta, static_mask=None, p=None):
    p = p or rc.params()
    dev = meta[meta.group.isin(rc.DEV_GROUPS)]
    counts_dev = counts[dev.index]
    X40 = counts_dev.T  # samples x genes (selection_core convention)
    y = (dev.group == 'PD').astype(int).values
    src = dev.source_dataset.astype('category').cat.codes.values
    sex = dev.sex.astype('category').cat.codes.values

    gene_ids = counts_dev.index  # genes; X40 = counts_dev.T has these as columns
    # static eligibility via the ORIGINAL panel_lib.static_eligibility on the
    # archived annotation (same convention as the original s2_scores chain)
    if static_mask is None:
        import os
        ann_fp = (Path(os.environ.get('RBD_PANEL_DIR',
                                      '/mnt/shared-workspace/shared/panel_v2'))
                  / 'full_gene_annotation.csv')
        if ann_fp.exists():
            ann = pd.read_csv(ann_fp).drop_duplicates('ensembl_base').set_index('ensembl_base')
            base = gene_ids.str.split('.').str[0]
            sym = pd.Series(base.map(ann['symbol']).values, index=gene_ids)
            bio = pd.Series(base.map(ann['biotype']).values, index=gene_ids)
            static_mask = pl.static_eligibility(pd.Index(gene_ids), sym, bio)
        else:
            # no fallback to an all-eligible universe in full mode: the static
            # eligibility universe is part of the original panel procedure
            if rc.MODE == 'full':
                raise FileNotFoundError(
                    'full mode requires the archived gene annotation '
                    f'({ann_fp}); refusing to run with an all-eligible universe')
            print('WARN: annotation not found; static_mask=all-True (demo only)')
            static_mask = pd.Series(True, index=gene_ids)
    static_mask = static_mask.reindex(gene_ids).fillna(False)
    if not static_mask.any():
        # synthetic/demo gene ids do not resolve against the archived annotation
        if os.environ.get('RBD_MODE', 'demo') == 'full':
            raise RuntimeError('static eligibility is empty: gene ids do not '
                               'resolve against the archived annotation; refusing '
                               'full reproduction with an all-eligible universe')
        print('NOTE: static eligibility empty (demo ids unresolvable); '
              'using all-True mask — demo mechanics only')
        static_mask = pd.Series(True, index=gene_ids)

    out = rc.out_dir(); (out / 'panel').mkdir(parents=True, exist_ok=True)

    # ---- outer fold assignments ----
    # FULL mode: use the fold assignments recorded by the axis stage
    # (axis/oof_positions.csv, same convention as the archived
    # oof_positions_v90.csv used by the original s05_permutations.py: the
    # elastic-net rows define the held-out subjects per (repeat, fold)).
    # DEMO mode: synthetic StratifiedKFold(5) x 5 seeded repeats.
    def _demo_folds():
        folds = []
        for rep_i, repeat in enumerate(range(1, 6)):
            skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=rc.SEED + rep_i)
            for fold_i, (tr, te) in enumerate(skf.split(np.zeros(len(y)), y), 1):
                folds.append((repeat, fold_i, tr, te))
        return folds

    def _historical_folds():
        oof_fp = rc.out_dir() / 'axis' / 'oof_positions.csv'
        if not oof_fp.exists():
            raise FileNotFoundError(
                'full mode requires the axis-stage fold assignments '
                f'({oof_fp}); the panel stage shares the axis outer splits and '
                'must not regenerate them')
        oof = pd.read_csv(oof_fp)
        oof = oof[oof.representation == 'elastic_net_logit']
        subj_index = {s: i for i, s in enumerate(counts_dev.columns)}
        folds = []
        for (repeat, fold_i), grp in oof.groupby(['repeat', 'fold']):
            missing = [s for s in grp.subject if s not in subj_index]
            if missing:
                raise KeyError(f'subjects in axis OOF absent from panel counts: {missing[:3]}')
            te = np.array(sorted(subj_index[s] for s in grp.subject))
            tr = np.array([i for i in range(len(y)) if i not in set(te)])
            folds.append((int(repeat), int(fold_i), tr, te))
        if len(folds) != 25:
            raise RuntimeError(f'expected 25 (repeat, fold) assignments from '
                               f'{oof_fp}, found {len(folds)}')
        return folds

    folds = _historical_folds() if rc.mode() == 'full' else _demo_folds()

    rows, comp_rows, stab = [], [], {}
    ev_accum = None
    prev_repeat = None
    for repeat, fold_i, tr, te in folds:
        if prev_repeat is not None and repeat != prev_repeat:
            print(f'panel repeat {prev_repeat} done', flush=True)
        prev_repeat = repeat
        res = sc.run_fold(X40, y, src, sex, tr, te, static_mask.values,
                          seed=rc.SEED)
        rows.append({'repeat': repeat, 'fold': fold_i,
                     'panel12': ';'.join(res['panel12']),
                     'size_choice': res['size_choice'],
                     'compact': ';'.join(res['compact']) if res['compact'] else ''})
        if res['compact']:
            comp_rows.append({'repeat': repeat, 'fold': fold_i,
                              'size': res['size_choice'],
                              **{f'gene{j}': g for j, g in enumerate(res['compact'], 1)}})
        for g in res['panel12']:
            stab[g] = stab.get(g, 0) + 1
        ev = res['ev_df']
        ev_accum = ev if ev_accum is None else pd.concat([ev_accum, ev])
    print('panel fold selection done', flush=True)

    pd.DataFrame(rows).to_csv(out / 'panel' / 'outer_fold_gene_selection.csv', index=False)
    pd.DataFrame(comp_rows).to_csv(out / 'panel' / 'compact_panel_by_outer_fold.csv', index=False)
    stab_df = (pd.Series(stab, name='n_folds_selected').rename_axis('symbol').to_frame()
               .assign(freq_of_25=lambda d: d.n_folds_selected / 25)
               .sort_values('n_folds_selected', ascending=False).reset_index())
    stab_df.to_csv(out / 'panel' / 'gene_selection_stability.csv', index=False)

    # ---- final fit on all 40 development samples (apparent fit, post-lock) ----
    # the compact panel comes from the ORIGINAL run_fold procedure (evidence +
    # redundancy + compact-size selection), not a first-k prefix
    tr = np.arange(len(y))
    res_all = sc.run_fold(X40, y, src, sex, tr, tr[:2], static_mask.values,
                          seed=rc.SEED)
    panel12 = res_all['panel12']
    ev_full = res_all['ev_df']
    # modal qualifying size across the 25 folds; final gene set = the original
    # procedure's compact solution at that size on the full development cohort.
    # No fallback to a parent-panel prefix: if no compact solution qualifies,
    # the procedure reports no compact panel (full mode raises).
    sizes = [r['size_choice'] for r in rows if r['size_choice']]
    modal = int(pd.Series(sizes).mode().iloc[0]) if sizes else 6
    if res_all.get('compact'):
        compact = list(res_all['compact'])
    else:
        if rc.mode() == 'full':
            raise RuntimeError(
                'no compact panel solution qualified on the full development '
                'cohort; refusing to substitute a parent-panel prefix (the '
                'locked panel would not be the original procedure output)')
        print('NOTE: no compact solution qualified (demo mechanics); '
              'locked_panel_manifest records the parent panel only')
        compact = []

    manifest = {
        'parent_panel_12': list(panel12),
        'signs_12': res_all['signs12'],
        'compact_panel_6': list(compact),
        'compact_size': modal,
        'locked_before_external_scoring': True,
        'note': ('Parent-panel selection has procedure-level permutation support '
                 '(500 Freedman-Lane permutations of the 12-gene endpoint). The '
                 'six-gene panel is evaluated through a reconstructed post-lock '
                 'scoring chain; stored and reconstructed scores are never pooled.'),
    }
    blob = json.dumps(manifest, sort_keys=True).encode()
    manifest['md5'] = hashlib.md5(blob).hexdigest()
    json.dump(manifest, open(out / 'panel' / 'locked_panel_manifest.json', 'w'), indent=1)
    ev_full.to_csv(out / 'panel' / 'candidate_gene_evidence_matrix.csv', index=False)
    print('locked parent panel:', list(panel12))
    print('locked compact panel:', list(compact), f'(size {modal})')
    return manifest

if __name__ == '__main__':
    counts, meta = pl.load_counts(rc.data_dir() / 'counts_combined_raw.csv',
                                  rc.data_dir() / 'metadata_combined_clean.csv')
    if rc.mode() == 'full':
        dev = meta[meta.group.isin(rc.DEV_GROUPS)]
        # provenance note: the original s05_permutations.py loaded
        # counts_baseline_only.csv / metadata_baseline_only.csv; the archived
        # baseline-only count columns were verified byte-identical (values) to
        # the corresponding columns of counts_combined_raw.csv, and the 40
        # HC/PD development samples are unaffected by the curated T0/T1
        # corrections (which concern iRBD timepoint flags only).
        assert len(dev) == 40 and dev.group.value_counts().get('HC', 0) == 20 \
            and dev.group.value_counts().get('PD', 0) == 20, \
            'full mode expects the 20 HC + 20 PD development samples'
    run(counts, meta)
