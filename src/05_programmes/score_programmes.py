"""score_programmes.py — analysis_scores chain (programme scores + compact6).

Full mode adapts the paths in s2_scores_ORIGINAL.py to the configured study directories.

The original chain (documented in its header):
  - median-of-ratios reference over static-eligible, all-positive genes of the
    40 training samples; per-sample size factors; log2(norm+1); per-gene OLS
    ~ diag+source+sex subtracting ONLY source+sex; frozen training z-params
    (frozen_pp_mu/sd.npy) verified to 5e-15 by the archived scoring comparison;
  - compact6_reconstructed = mean of sign-oriented frozen z-genes;
  - programme scores = mean of direction * log2(CPM+1) over locked oriented
    genes (locked_signatures_oriented.csv; monocyte signature from the
    back-projection signature file);
  - joins stored axis positions and projects the archived 25-fold iRBD medians.

Controlled inputs (see config/gene_sets/README.md):
  frozen_gene_order.csv, frozen_pp_mu.npy, frozen_pp_sd.npy,
  locked_signatures_oriented.csv, compact_panel_final.csv, primary_axis.csv,
  rbd_projection_all_fits.csv, full_gene_annotation.csv, activated_monocyte
  identity signature.
"""
import os
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
sys.path.insert(0, str(Path(__file__).parent.parent))

import repo_common as rc

ORIGINAL = Path(__file__).parent / 's2_scores_ORIGINAL.py'

# hardcoded original paths -> runtime equivalents (path adaptation ONLY)
PATH_MAP = [
    (r"UP = '/mnt/user-uploads'", "UP = os.environ.get('RBD_DATA_DIR', '/mnt/user-uploads')"),
    (r"M = '/mnt/results/outputs/pd_molecular_axis'",
     "M = os.environ.get('RBD_ARCHIVE_DIR', '/mnt/results/outputs/pd_molecular_axis')"),
    (r"CK = '/mnt/shared-workspace/shared/panel_v2'",
     "CK = os.environ.get('RBD_PANEL_DIR', '/mnt/shared-workspace/shared/panel_v2')"),
    (r"OUT = '/mnt/shared-workspace/shared/clinical_update/scores_out'",
     "OUT = str(Path(os.environ.get('RBD_OUT_DIR', 'outputs')) / 'scores')"),
    (r"f'{M}/biological_validation/02_locked_signatures/locked_signatures_oriented.csv'",
     "f'{M}/biological_validation/02_locked_signatures/locked_signatures_oriented.csv'"),
]


def main():
    if rc.mode() == 'demo':
        # DEMO: the ORIGINAL chain requires archived frozen objects
        # (frozen_gene_order.csv, frozen_pp_mu/sd.npy, compact_panel_final.csv,
        # locked_signatures_oriented.csv, frozen_programmes.json, the archived
        # annotation) that are data-derived and NOT shipped. A clean extraction
        # of the package therefore demonstrates the programmes stage with the
        # self-contained synthetic scorer (same documented chain mechanics).
        import score_programmes_demo
        score_programmes_demo.main()
        return
    txt = ORIGINAL.read_text()
    if rc.mode() == 'full':
        # fail loudly and specifically if the archived frozen objects are absent
        import pandas as _pd
        _need = [
            ('frozen_gene_order.csv', 'archived frozen objects'),
            ('frozen_pp_mu.npy', 'archived frozen objects'),
            ('frozen_pp_sd.npy', 'archived frozen objects'),
            ('biomarker_panel_v2_FINAL/06_compact_panel/compact_panel_final.csv',
             'archived panel objects'),
            ('biomarker_panel_v2_FINAL/11_irbd_projection/baseline_iRBD_scores.csv',
             'archived projection objects'),
            ('biological_validation/02_locked_signatures/locked_signatures_oriented.csv',
             'archived signature objects'),
            ('biological_validation/09_longitudinal/frozen_programmes.json',
             'archived signature objects'),
        ]
        _missing = [p for p, _ in _need
                    if not (Path(os.environ.get('RBD_ARCHIVE_DIR',
                                               '/mnt/results/outputs/pd_molecular_axis')) / p).exists()]
        _ann = Path(os.environ.get('RBD_PANEL_DIR', '/mnt/shared-workspace/shared/panel_v2')) / 'full_gene_annotation.csv'
        if _missing or not _ann.exists():
            raise FileNotFoundError(
                'full mode requires the archived frozen/panel/signature objects '
                f'(missing: {_missing + ([] if _ann.exists() else ["full_gene_annotation.csv"])}); '
                'these are data-derived and not shipped — they document-only '
                'reconstruct from controlled-access inputs')
    for pat, rep in PATH_MAP:
        txt_new = re.sub(pat.replace('/', r'/'), rep, txt) if False else txt.replace(pat, rep)
        assert txt_new != txt or pat in txt_new, f'path pattern not found: {pat}'
        txt = txt_new
    assert "os.environ.get('RBD_DATA_DIR'" in txt, 'path adaptation failed'
    out = rc.out_dir(); (out / 'scores').mkdir(parents=True, exist_ok=True)
    code = compile(txt, str(ORIGINAL), 'exec')
    g = {'__name__': '__main__', '__file__': str(ORIGINAL),
         'Path': Path, 'os': os}
    exec(code, g)


if __name__ == '__main__':
    main()
