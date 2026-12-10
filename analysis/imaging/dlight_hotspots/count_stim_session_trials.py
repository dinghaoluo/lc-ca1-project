'''
Created on Thu Dec 10 2026

tabulate the ctrl trials, stim events and split set size of each stim session

@author: Dinghao Luo
'''

#%% imports
import sys
from pathlib import Path

repo_root = Path(__file__).resolve().parents[3]
if str(repo_root) not in sys.path:
    sys.path.insert(0, str(repo_root))
if str(repo_root / 'utils') not in sys.path:
    sys.path.insert(0, str(repo_root / 'utils'))

import project_paths as pp

import numpy as np
import pandas as pd

import compare_ctrl_stim_dlight as comparison

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT


#%% table
def trial_counts():
    fraction = pd.read_csv(OUTPUT_ROOT / 'up_fraction_ctrl_stim.csv')
    split = pd.read_csv(OUTPUT_ROOT / 'up_reliability_split.csv').set_index('rec_id')
    fraction = fraction.loc[~fraction.rec_id.isin(comparison.EXCLUDED_SESSIONS)]
    table = fraction[['rec_id', 'animal', 'n_ctrl_available', 'n_stim_events']] \
        .rename(columns={'n_ctrl_available': 'n_ctrl_trials'})
    table['n_per_set'] = split.n_per_set.reindex(table.rec_id).to_numpy()
    # both saved tables count the same stim events, and the set size is half of them
    assert np.array_equal(split.n_stim_events.reindex(table.rec_id), table.n_stim_events)
    assert np.array_equal(table.n_per_set, table.n_stim_events // 2)
    return table.reset_index(drop=True)


#%% report
def spread(values):
    return f'{values.median():g} [{values.quantile(0.25):g}, {values.quantile(0.75):g}], ' \
           f'range {values.min()} to {values.max()}'


def append_log(table):
    used = 2 * table.n_per_set / table.n_ctrl_trials
    lines = [
        '', '## 10 December 2026: trial counts of the stim sessions', '',
        f'{comparison.EXCLUSION_NOTE} The ctrl trials are the run-onset ctrl trials of each '
        f'session (n_ctrl_available in up_fraction_ctrl_stim.csv), the stim events every detected '
        f'event, and n per set the set size of up_reliability_split.csv, half the stim event '
        f'count rounded down. Median [IQR] across the {len(table)} sessions '
        f'({table.animal.nunique()} animals): ctrl trials {spread(table.n_ctrl_trials)}; stim '
        f'events {spread(table.n_stim_events)}; n per set {spread(table.n_per_set)}. The two ctrl '
        f'sets of a split use {used.median():.2f} of the ctrl trials at the median (range '
        f'{used.min():.2f} to {used.max():.2f}).', '',
        'Per-session counts: outputs/da_hotspots/trial_counts_stim_sessions.csv.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'trial_counts_stim_sessions.csv'
    if output.exists():
        raise FileExistsError(output)
    table = trial_counts()
    table.to_csv(output, index=False)
    print(table.to_string(index=False), flush=True)
    append_log(table)


if __name__ == '__main__':
    main()
