"""repo_common.py — shared paths, configuration loading and constants.

All scripts read their inputs from a configurable data directory and write to a
configurable output directory (set via environment variables or CLI arguments),
so the repository never hard-codes institutional paths.

RECONSTRUCTED component: written for this repository release to collect shared
constants; the constants themselves reproduce the values documented in the
archived analysis records (see PROVENANCE.md).
"""
import os
from pathlib import Path

# Master seed documented in the archived analysis records (panel_lib.SEED).
SEED = 20260915

def data_dir() -> Path:
    return Path(os.environ.get('RBD_DATA_DIR', 'data/original'))

def out_dir() -> Path:
    return Path(os.environ.get('RBD_OUT_DIR', 'outputs'))

def config_dir() -> Path:
    return Path(os.environ.get('RBD_CONFIG_DIR', 'config'))

def mode() -> str:
    """Execution mode: 'demo' (synthetic data) or 'full' (real cohort data)."""
    return os.environ.get('RBD_MODE', 'demo')

def load_yaml(path):
    import yaml
    with open(path) as fh:
        return yaml.safe_load(fh)

def params() -> dict:
    """Full analysis parameter set (config/analysis_parameters.yaml)."""
    return load_yaml(config_dir() / 'analysis_parameters.yaml')

# Canonical group labels used throughout the pipeline.
GROUPS = ['HC', 'RBD', 'PD']          # HC is the DESeq2 reference level
DEV_GROUPS = ['HC', 'PD']             # discovery restricted to 40 HC+PD development samples

# Output column names fixed by the archived reference files.
REP_FAMILIES = ['elastic_net_logit', 'linear_svm', 'supervised_pca', 'sparse_pls',
                'unsupervised_pca', 'nmf']
