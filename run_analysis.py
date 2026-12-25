#!/usr/bin/env python3
"""Run selected stages on synthetic or controlled inputs.

  python run_analysis.py --mode demo --stages cohort
  python run_analysis.py --mode full --stages cohort,de

Use --help for stage names. Supply subsets in dependency order.
The demo writes synthetic outputs to outputs_demo/. Full mode requires
the curated index table. See README.md for separate analyses and inputs.
"""
import argparse
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).parent
SRC = ROOT / 'src'

PYTHON_STAGES = {
    'cohort':        '01_cohort/build_cohort.py',
    'programmes':    '05_programmes/score_programmes.py',
    'axis':          '06_axis_pipeline/run_axis_pipeline.py',
    'axis_sensitivity': '06b_axis_sensitivity/run_axis_sensitivity.py',
    'panel':         '07_panel/run_panel_selection.py',
    'projection':    '08_projection/project_irbd.py',
    'longitudinal':  '09_longitudinal/paired_tests.py',
    'singlecell':    '11_singlecell/localisation_tests.py',
    'clinical':      '13_clinical/build_s12_s13.py',
}
R_STAGES = {
    'de':            '02_differential_expression/deseq2_primary.R',
    'pathway':       '03_pathway/run_fgsea.R',
    'wgcna':         '04_wgcna/run_wgcna.R',
    'deconvolution': '10_deconvolution/run_deconvolution.R',
}
STAGE_ORDER = ['cohort', 'de', 'pathway', 'wgcna', 'programmes', 'axis',
               'axis_sensitivity', 'panel', 'projection', 'longitudinal',
               'deconvolution', 'singlecell', 'clinical']


def setup_env(mode):
    env = os.environ.copy()
    root = str(ROOT)
    env['RBD_MODE'] = mode
    if mode == 'demo':
        env['RBD_DATA_DIR'] = str(ROOT / 'data' / 'synthetic')
        env['RBD_OUT_DIR'] = str(ROOT / 'outputs_demo')
    else:
        env['RBD_DATA_DIR'] = env.get('RBD_DATA_DIR', str(ROOT / 'data' / 'original'))
        env['RBD_OUT_DIR'] = env.get('RBD_OUT_DIR', str(ROOT / 'outputs'))
    env['RBD_CONFIG_DIR'] = env.get('RBD_CONFIG_DIR', str(ROOT / 'config'))
    # FULL mode: the curated analytical T0 table (controlled access) defines the
    # 34 index samples; it must be staged in the data directory and is passed to
    # the R stages via RBD_INDEX_TABLE. DEMO mode never reads an index table.
    if mode == 'full':
        t0 = Path(env['RBD_DATA_DIR']) / 'cross_sectional_n34.csv'
        if not t0.exists():
            raise FileNotFoundError(
                f'full mode requires the curated analytical T0 cohort table '
                f'(cross_sectional_n34.csv, controlled access) in the data '
                f'directory ({env["RBD_DATA_DIR"]}); raw timepoint flags are '
                'unreliable and must not be used to derive the 34 index samples')
        env['RBD_INDEX_TABLE'] = str(t0)
    else:
        env.pop('RBD_INDEX_TABLE', None)
    env['PYTHONPATH'] = str(SRC) + os.pathsep + env.get('PYTHONPATH', '')
    return env


def run_stage(mode, stage, env):
    if stage == 'figures':
        print('[skip] figures stage is run from the archived rebuild script; '
              'see src/14_figures/02_rebuild_figure4.py')
        return True
    if stage in PYTHON_STAGES:
        script = SRC / PYTHON_STAGES[stage]
        cmd = [sys.executable, str(script)]
    elif stage in R_STAGES:
        script = SRC / R_STAGES[stage]
        rscript = os.environ.get('RSCRIPT', 'Rscript')
        cmd = [rscript, str(script)]
    else:
        raise ValueError(stage)
    print(f'[{mode}] running {stage}: {" ".join(cmd)}', flush=True)
    r = subprocess.run(cmd, env=env, cwd=str(ROOT))
    ok = r.returncode == 0
    print(f'[{mode}] stage {stage}: {"OK" if ok else "FAILED"}')
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--mode', choices=['demo', 'full'], required=True)
    ap.add_argument('--stages', default='all',
                    help='comma-separated subset of: ' + ','.join(STAGE_ORDER))
    args = ap.parse_args()

    if args.mode == 'demo' and not (ROOT / 'data' / 'synthetic' / 'counts_combined_raw.csv').exists():
        print('synthetic data missing; generating...', flush=True)
        subprocess.run([sys.executable, str(ROOT / 'data' / 'synthetic' / 'generate_synthetic.py')],
                       check=True)

    env = setup_env(args.mode)
    stages = STAGE_ORDER if args.stages == 'all' else args.stages.split(',')
    results = {}
    for s in stages:
        results[s] = run_stage(args.mode, s, env)
    print('\nsummary:')
    for s, ok in results.items():
        print(f'  {s:15s} {"OK" if ok else "FAILED"}')
    if args.mode == 'demo':
        print('\nSynthetic outputs demonstrate execution only.')
    sys.exit(0 if all(results.values()) else 1)


if __name__ == '__main__':
    main()
