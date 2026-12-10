'''
Created on Thu Dec 10 2026

follow how reliably the endogenous Dbh-dLight Up calls repeat between disjoint trial sets as the
number of trials per set grows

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

from concurrent.futures import ProcessPoolExecutor

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from analyse_stim_session_reliability import pair_measures, set_up_pct
from analyse_up_reliability_split import N_SPLITS, pair_counts, up_call
from grid_response_test import quantify_grid_response
from validate_grid_response_test import event_frames, load_inputs, recnames

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
SEED        = 42
SET_SIZES   = (10, 20, 40, 80)
LEVELS      = ('10', '20', '40', '80', 'half')
MEASURES    = (('set_up_pct', '% Up ACRs per set'),
               ('up_in_b', 'Fraction of Up in A Up in B'),
               ('other_in_b', 'Fraction of Other in A Up in B'),
               ('normalised_overlap', 'Normalised Up overlap'))


#%% Up calls on disjoint trial sets
def recording_counts(recname):
    traces, behaviour, profile, _ = load_inputs(recname)
    frames = event_frames(behaviour)[0]
    counts = []
    for level, size in zip(LEVELS, SET_SIZES + (len(frames) // 2,)):
        if 2 * size > len(frames):
            continue
        # reset for each set size, so the sets of a smaller n are the first trials of the larger
        rng = np.random.RandomState(SEED)
        for split in range(N_SPLITS):
            order = rng.permutation(len(frames))
            # quantify_grid_response with its defaults, as for the saved Up flags
            a, b = [up_call(quantify_grid_response(traces, frames[order[first:first + size]]))
                    for first in (0, size)]
            counts.append(dict(rec_id=recname, animal=recname.split('-')[0],
                               n_trials=len(frames), n_acr=len(profile), level=level,
                               set_size=size, split=split, **pair_counts(a, b)))
    return pd.DataFrame(counts)


def recording_measures(counts):
    rows = []
    for (recname, level), split in counts.groupby(['rec_id', 'level'], sort=False):
        first = split.iloc[0]
        rows.append(dict(rec_id=recname, animal=first.animal, n_trials=first.n_trials,
                         n_acr=first.n_acr, level=level, set_size=first.set_size,
                         set_up_pct=set_up_pct(split, first.n_acr),
                         **pair_measures(split, first.n_acr)))
    return pd.DataFrame(rows)


#%% figure and report
def make_figure(table, stim, path):
    figure, axes = plt.subplots(1, len(MEASURES), figsize=(13.2, 3.5))
    fixed = table.loc[table.level.ne('half')].groupby('set_size')
    half = table.loc[table.level.eq('half')]
    for axis, (measure, ylabel) in zip(axes, MEASURES):
        for _, recording in table.sort_values('set_size').groupby('rec_id'):
            axis.plot(recording.set_size, recording[measure], color='0.8', linewidth=0.5)
        axis.plot(fixed[measure].median().index, fixed[measure].median(), 'ko-', linewidth=2,
                  markersize=4, label='median, endogenous')
        axis.plot(half.set_size.median(), half[measure].median(), 'kD', markersize=6,
                  label='median, half of all trials')
        axis.scatter(stim.n_per_set, stim[f'ctrl_ctrl_{measure}'], s=14, color='C3', zorder=3,
                     label='stim sessions, ctrl vs ctrl')
        if measure == 'normalised_overlap':
            axis.axhline(0, color='0.5', linestyle='--', linewidth=0.8)
        axis.set_xscale('log', base=2)
        axis.set_xticks([4, 10, 20, 40, 80], ['4', '10', '20', '40', '80'])
        axis.set_xlabel('Trials per set')
        axis.set_ylabel(ylabel)
        axis.spines[['top', 'right']].set_visible(False)
    axes[0].legend(frameon=False, fontsize=7)
    figure.tight_layout()
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)


def append_log(table, stim):
    trials = table.drop_duplicates('rec_id').n_trials
    half = table.loc[table.level.eq('half'), 'set_size']
    absent = [level for level in LEVELS if level not in set(table.level)]
    validation = pd.read_parquet(OUTPUT_ROOT / 'aligned_validation_per_recording.parquet')
    lines = [
        '', '## 10 December 2026: Up reliability against trial number in the endogenous recordings',
        '',
        f'The {trials.size} Dbh-dLight recordings ({table.animal.nunique()} animals) and their '
        f'run-onset trials are those of the saved Up flags (validate_grid_response_test.py), '
        f'{trials.min()} to {trials.max()} trials per recording (median {trials.median():g}). Up is '
        f'called in each trial set with quantify_grid_response and its defaults (1,000 circular '
        f'shifts, seed 42) and the 95th-percentile and effect-size rule, over the valid non-edge '
        f'ACRs; on all trials this CPU test agrees with the saved flags in a median of '
        f'{100 * validation.up_agreement.median():.1f}% of ACRs per recording, and the saved flags '
        f'give a median of {validation.saved_up_pct.median():.3g}% Up. For each n of 10, 20, 40, '
        f'80 and half the trials rounded down ({half.min()} to {half.max()}), a recording enters '
        f'only if it has at least 2n trials; RandomState({SEED}) is reset for each recording and '
        f'n, and each of {N_SPLITS} splits permutes the trials and takes the first n and the next '
        f'n as sets A and B, so the sets of a smaller n are the first trials of the larger ones. '
        f'The measures are those of the stim-session entry: % Up per set (mean over both sets and '
        f'the splits), the fraction of Up in A that are Up in B (mean over splits with an Up ACR in '
        f'A), the fraction of Other in A that are Up in B, and the normalised overlap.'
        + (f' No recording has the {2 * SET_SIZES[LEVELS.index(absent[0])]} trials that n = '
           f'{absent[0]} needs.' if absent else ''), '',
    ]
    for measure, label in MEASURES:
        spread = []
        for level in LEVELS:
            values = table.loc[table.level.eq(level), measure].dropna()
            if len(values) == 0:
                continue
            low, median, high = np.percentile(values, [25, 50, 75])
            name = 'half' if level == 'half' else f'n={level}'
            spread.append(f'{name} {median:.3g} [{low:.3g}, {high:.3g}], {len(values)} recordings')
        values = stim[f'ctrl_ctrl_{measure}'].dropna()
        low, median, high = np.percentile(values, [25, 50, 75])
        lines.append(f'{label}, median [IQR]: {"; ".join(spread)}. Stim sessions, ctrl vs ctrl at '
                     f'their own n ({stim.n_per_set.min()} to {stim.n_per_set.max()}, median '
                     f'{stim.n_per_set.median():g}): {median:.3g} [{low:.3g}, {high:.3g}], '
                     f'{len(values)} sessions.')
    lines += ['', 'Figure: figures/dlight_hotspots/up_reliability_vs_trials.png.',
              'Per recording and n: outputs/da_hotspots/up_reliability_vs_trials.csv; per-split '
              'counts: outputs/da_hotspots/up_reliability_vs_trials_counts.csv.', '']
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'up_reliability_vs_trials.csv'
    counts_output = OUTPUT_ROOT / 'up_reliability_vs_trials_counts.csv'
    figure = FIGURE_ROOT / 'up_reliability_vs_trials.png'
    for path in (output, counts_output, figure):
        if path.exists():
            raise FileExistsError(path)
    stim = pd.read_csv(OUTPUT_ROOT / 'stim_session_reliability.csv')
    counts = []
    # about 80 minutes on one core, and the recordings do not depend on each other
    with ProcessPoolExecutor(max_workers=6) as pool:
        for recname, recording in zip(recnames, pool.map(recording_counts, recnames)):
            counts.append(recording)
            print(f'{recname}: {recording.level.nunique()} set sizes', flush=True)
    counts = pd.concat(counts)
    counts.to_csv(counts_output, index=False)
    table = recording_measures(counts)
    table.to_csv(output, index=False)
    make_figure(table, stim, figure)
    append_log(table, stim)


if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
