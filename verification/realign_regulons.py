"""Write a separate, row-aligned Table 8 donor test CSV from archived P values."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control


def realign(source, destination):
    data = pd.read_csv(source, float_precision='round_trip')
    if data['net'].value_counts(dropna=False).to_dict() != {'DoRothEA': 2000, 'CollecTRI': 3376}:
        raise ValueError('Unexpected network sizes')
    keys = ['net', 'cell_type', 'regulon']
    if data[keys].isna().any().any() or data.duplicated(keys).any():
        raise ValueError('Missing or duplicate test keys')
    for network, group in data.groupby('net'):
        adjusted = false_discovery_control(group['p'].to_numpy(), method='bh')
        if not np.allclose(np.sort(group['p_BH']), np.sort(adjusted), atol=1e-12, rtol=0):
            raise ValueError(f'Archived BH distribution differs for {network}')
        data.loc[group.index, 'p_BH'] = adjusted
    with Path(destination).open('x', newline='', encoding='utf-8') as out:
        data.to_csv(out, index=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source')
    parser.add_argument('destination')
    args = parser.parse_args()
    realign(args.source, args.destination)
