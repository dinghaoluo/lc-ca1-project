'''
Created on Thu Dec 10 2026

count the ctrl trials that share a run-onset frame with another trial, and how often the two ctrl
sets of the reliability splits share an onset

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
from analyse_up_reliability_split import N_SPLITS
from up_fraction_ctrl_stim import SEED, SESSION_ROOT

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT


#%% shared onsets
def session_row(row):
    recname = row.session
    labels = pd.read_parquet(SESSION_ROOT / recname / f'{recname}_per_acr_trial.parquet',
                             columns=['condition', 'trial_index', 'onset_frame'])
    ctrl = labels.loc[labels.condition.eq('ctrl'), ['trial_index', 'onset_frame']].drop_duplicates()
    ctrl_frames = ctrl.onset_frame.to_numpy(dtype=int)
    stim_frames = comparison.load_events(recname).onset_frame.to_numpy(dtype=int)
    groups = ctrl.loc[ctrl.onset_frame.duplicated(keep=False)].groupby('onset_frame').trial_index
    # replay the permutations of split_counts, which permute the ctrl and then the stim frames
    n = len(stim_frames) // 2
    rng = np.random.RandomState(SEED)
    across = within = 0
    for _ in range(N_SPLITS):
        order = rng.permutation(ctrl_frames)
        rng.permutation(stim_frames)
        first, second = order[:n], order[n:2 * n]
        across += np.intersect1d(first, second).size > 0
        within += len(np.unique(first)) < n or len(np.unique(second)) < n
    return dict(rec_id=recname, animal=row.animal, n_ctrl_trials=len(ctrl_frames),
                n_unique_onsets=len(np.unique(ctrl_frames)), n_shared_onsets=groups.ngroups,
                largest_group=groups.size().max() if groups.ngroups else 0,
                consecutive=bool((groups.agg(np.ptp) == groups.size() - 1).all()),
                splits_shared_across_sets=int(across), splits_shared_within_set=int(within))


def matches_split_table(table):
    # the 18 November split table against the held-out medians of 10 December
    split = pd.read_csv(OUTPUT_ROOT / 'amplitude_ctrl_stim_split.csv')
    split = split.loc[split.channel.eq('dlight')].set_index(['rec_id', 'group'])
    held = pd.read_csv(OUTPUT_ROOT / 'amplitude_up_other_change.csv').set_index('rec_id')
    matched = []
    for recname in table.rec_id:
        earlier = np.concatenate([split.loc[(recname, group), ['median_ctrl', 'median_stim',
                                                                'median_stim_minus_ctrl']]
                                  .to_numpy(float) for group in ('ctrl_up', 'other')])
        later = held.loc[recname, [f'{group}_{column}' for group in ('up', 'other')
                                   for column in ('median_ctrl', 'median_stim', 'acr_change')]] \
            .to_numpy(float)
        matched.append(np.allclose(earlier, later, rtol=1e-9, equal_nan=True))
    return np.array(matched)


#%% report
def append_log(table):
    shared = table.loc[table.n_shared_onsets > 0]
    lines = [
        '', '## 10 December 2026: ctrl trials that share a run-onset frame', '',
        f'{comparison.EXCLUSION_NOTE} Looking for why the 18 November split table '
        f'(amplitude_ctrl_stim_split.csv) agrees with the held-out medians of today in only '
        f'{table.matches_split_table.sum()} of {len(table)} sessions, I found ctrl trials in '
        f'per_acr_trial.parquet whose run-onset frame is also the onset of another trial: '
        f'{len(shared)} sessions ({shared.animal.nunique()} animals) hold '
        f'{shared.n_shared_onsets.sum()} such onsets, each shared by at most '
        f'{table.largest_group.max()} trials, '
        f'{"always" if shared.consecutive.all() else "not always"} with consecutive trial '
        f'indices, so {(table.n_ctrl_trials - table.n_unique_onsets).sum()} trial entries repeat '
        f'an onset. Scripts that take the ctrl trials as unique (trial_index, onset_frame) pairs '
        f'(up_fraction_ctrl_stim.py, amplitude_ctrl_stim_split.py, analyse_up_reliability_split.py '
        f'and the trial counts above) count such an onset once per trial, while '
        f'plot_panel_lc_stim_v2.py takes the unique onset frames. The sessions where the two '
        f'amplitude tables disagree are '
        f'{"exactly" if set(shared.rec_id) == set(table.loc[~table.matches_split_table, "rec_id"]) else "not exactly"} '
        f'the sessions with shared onsets. In the reliability splits (replayed from the same '
        f'RandomState({SEED})), the two ctrl sets of a split share an onset in '
        f'{table.splits_shared_across_sets.sum()} of {N_SPLITS * len(table)} splits '
        f'({(table.splits_shared_across_sets > 0).sum()} sessions, at most '
        f'{table.splits_shared_across_sets.max()} of {N_SPLITS} in one), and one set holds an onset '
        f'twice in {table.splits_shared_within_set.sum()} splits; both make the two ctrl sets more '
        f'alike than disjoint trials would. Nothing has been rerun with unique onsets.', '',
        'Per session: outputs/da_hotspots/shared_ctrl_onsets.csv.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'shared_ctrl_onsets.csv'
    if output.exists():
        raise FileExistsError(output)
    table = pd.DataFrame([session_row(row) for _, row in comparison.final_sessions().iterrows()])
    table['matches_split_table'] = matches_split_table(table)
    table.to_csv(output, index=False)
    print(table.to_string(index=False), flush=True)
    append_log(table)


if __name__ == '__main__':
    main()
