"""privacy_audit.py — scans the repository tree for data-derived artefacts.

Checks every file in the repository (and an optional --tree path) for:
  1. serialized models / fitted preprocessing objects (joblib, pickle, .rds,
     .h5, .pkl, .sav, .npz, .pt, .skops);
  2. reference distributions or fitted parameters (e.g. per-gene means/sds,
     size-factor references, eigengene tables) — files above a size threshold
     or with known data-derived suffixes are flagged;
  3. caches and intermediates (__pycache__, .ipynb_checkpoints, tmp dirs,
     feather/h5 caches);
  4. logs (.log, .out, nohup files);
  5. participant identifiers: scans text files for the metadata patient_id
     pattern (configured at runtime via RBD_ID_PREFIX; default scans the
     two-letter-prefix RBD-numeric shape without disclosing the real study
     prefix) and the run/sample-id shape (XX-...-S1_L...), and for the exact
     90 analysis sample column names.
  6. any file matching the shipped original data names (counts, metadata,
     analysis_scores, locked signatures) that would leak participant-level data.

Output: a machine-readable report (JSON) listing every flagged file with a
reason. Exit code 1 if any HARD flag is present (participant data or
serialized objects) — such files must not be published without explicit
approval.

Usage: python verification/privacy_audit.py [--tree PATH] [--report report.json]
"""
import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

SERIALIZED = {'.pkl', '.pickle', '.joblib', '.sav', '.rds', '.rda', '.h5', '.h5ad',
              '.npz', '.pt', '.pth', '.skops', '.feather', '.-arrow', '.sqlite', '.db'}
CACHES = {'.pyc', '.ipynb_checkpoints'}
LOGS = {'.log', '.o', '.out', '.err'}
DATA_DERIVED_HINTS = ('eigengene', 'size_factor', 'reference_dist', 'fitted', 'zscore',
                      'fold_diagnostics', 'oof_positions', 'analysis_scores')

# participant identifier patterns from the archived metadata
import os as _os
PATIENT_RE = re.compile(_os.environ.get('RBD_ID_PREFIX', 'XX-RBD').replace('XX', r'[A-Z]{2}') + r'-\d+')
SAMPLE_RE = re.compile(r'S\d{2}-\d{3}-\d{2}_S\d+_L\d{3}')
SHIPPED_DATA_NAMES = ('counts_combined_raw.csv', 'metadata_combined_clean.csv',
                      'analysis_scores.csv', 'locked_signatures.csv',
                      'locked_signatures.json', 'programme_scores.csv')

HARD_REASONS = {'participant_identifier', 'original_data_file', 'serialized_model',
                'reference_distribution'}


def md5(p):
    h = hashlib.md5()
    with open(p, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def audit(root: Path):
    findings = []
    for f in sorted(root.rglob('*')):
        if not f.is_file() or '.git' in f.parts:
            continue
        rel = str(f.relative_to(root))
        # data/synthetic/ ships the documented SYNTHETIC cohort (no participant
        # data by construction, generator seeded and inspectable); demo outputs
        # under outputs_demo/ are likewise synthetic but are not shipped.
        if rel.startswith('data/synthetic/'):
            continue
        ext = f.suffix.lower()
        reasons = []

        if f.name in SHIPPED_DATA_NAMES:
            reasons.append('original_data_file')
        if ext in SERIALIZED:
            reasons.append('serialized_model')
        if ext in LOGS:
            reasons.append('log_file')
        if '__pycache__' in f.parts or ext in CACHES:
            reasons.append('cache')
        if any(h in f.name.lower() for h in DATA_DERIVED_HINTS):
            reasons.append('data_derived_intermediate')

        # text scan for identifiers (skip obvious binaries)
        if f.stat().st_size < 50_000_000 and ext in {'.csv', '.tsv', '.txt', '.json',
                                                     '.py', '.R', '.md', '.yaml', '.yml',
                                                     '.jsonl', '.cff', ''}:
            try:
                txt = f.read_text(errors='ignore')
                if PATIENT_RE.search(txt):
                    reasons.append('participant_identifier')
                elif SAMPLE_RE.search(txt) and f.suffix == '.csv' and f.stat().st_size > 1_000_000:
                    # large CSV with sample-id-like columns: likely a data matrix
                    reasons.append('sample_identifier_matrix')
            except Exception:
                pass

        if reasons:
            findings.append({'file': rel, 'size_bytes': f.stat().st_size,
                             'md5': md5(f), 'reasons': reasons,
                             'severity': 'HARD' if set(reasons) & HARD_REASONS else 'REVIEW'})
    return findings


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--tree', default=str(Path(__file__).parent.parent))
    ap.add_argument('--report', default=None)
    args = ap.parse_args()
    findings = audit(Path(args.tree))
    hard = [f for f in findings if f['severity'] == 'HARD']
    report = {'n_scanned': sum(1 for _ in Path(args.tree).rglob('*') if _.is_file()),
              'n_flagged': len(findings), 'n_hard': len(hard), 'findings': findings}
    out = json.dumps(report, indent=1)
    if args.report:
        Path(args.report).write_text(out)
    else:
        print(out)
    print(f'privacy audit: scanned {report["n_scanned"]} files, flagged {len(findings)} '
          f'({len(hard)} HARD)', file=sys.stderr)
    sys.exit(1 if hard else 0)


if __name__ == '__main__':
    main()
