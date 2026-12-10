'''
Created on Thu Dec 10 2026

count the repeated run-onset frames of the endogenous Dbh-dLight recordings, and how often the two
sets of the trial-number splits share an onset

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

from analyse_up_reliability_split import N_SPLITS
from analyse_up_reliability_vs_trials import LEVELS, SEED, SET_SIZES
from validate_grid_response_test import RAW_ROOT, event_frames, load_behaviour, recnames

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT


#%% shared onsets
def recording_rows(recname):
    frames = event_frames(load_behaviour(RAW_ROOT / 'behaviour_profile' / f'{recname}.pkl'))[0]
    rows = []
    for level, size in zip(LEVELS, SET_SIZES + (len(frames) // 2,)):
        if 2 * size > len(frames):
            continue
        # replay the permutations of recording_counts
        rng = np.random.RandomState(SEED)
        across = within = 0
        for _ in range(N_SPLITS):
            order = rng.permutation(len(frames))
            first, second = frames[order[:size]], frames[order[size:2 * size]]
            across += np.intersect1d(first, second).size > 0
            within += len(np.unique(first)) < size or len(np.unique(second)) < size
        rows.append(dict(rec_id=recname, n_trials=len(frames),
                         n_repeated=len(frames) - len(np.unique(frames)), level=level,
                         set_size=size, splits_shared_across_sets=int(across),
                         splits_shared_within_set=int(within)))
    return rows


#%% report
def append_log(table):
    recordings = table.drop_duplicates('rec_id')
    repeated = recordings.loc[recordings.n_repeated > 0]
    counts = []
    for level in LEVELS:
        subset = table.loc[table.level.eq(level)]
        if len(subset):
            name = 'half' if level == 'half' else f'n={level}'
            counts.append(f'{name} {subset.splits_shared_across_sets.sum()} and '
                          f'{subset.splits_shared_within_set.sum()} of {N_SPLITS * len(subset)}')
    lines = [
        '', '## 10 December 2026: repeated run onsets in the endogenous recordings', '',
        f'After finding ctrl trials that share an onset in the stim sessions, I checked the run-onset '
        f'trials of the {len(recordings)} Dbh-dLight recordings, as validate_grid_response_test.py '
        f'takes them for the saved Up flags: {len(repeated)} recordings repeat an onset frame, '
        f'{repeated.n_repeated.sum()} repeats in all (at most {repeated.n_repeated.max()} in one). '
        f'The saved flags and the trial-number splits keep the repeats, as the brief asked for the '
        f'test exactly as for the saved flags. Replaying the splits from the same '
        f'RandomState({SEED}), the splits in which sets A and B share an onset, and in which one set '
        f'holds an onset twice, are: {"; ".join(counts)}. Nothing has been rerun with unique '
        f'onsets.', '',
        'Per recording and n: outputs/da_hotspots/shared_run_onsets_endogenous.csv.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'shared_run_onsets_endogenous.csv'
    if output.exists():
        raise FileExistsError(output)
    table = pd.DataFrame([row for recname in recnames for row in recording_rows(recname)])
    table.to_csv(output, index=False)
    append_log(table)


if __name__ == '__main__':
    main()
