'''
Created on Fri Dec 11 2026

repeat the stim-session split reliability with every ctrl trial and every stimulation event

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

import compare_ctrl_stim_dlight as comparison
from analyse_stim_sessions_valid_acrs import (MEASURES as SPLIT_MEASURES, session_inputs,
                                              split_measures, spread)
from analyse_up_reliability_split import CHECK, N_SPLITS, PAIRS, pair_counts, up_call
from grid_response_test import quantify_grid_response
from up_fraction_ctrl_stim import N_SHUFFLE, SEED, SESSION_ROOT, stimulation_test

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
MEASURES    = SPLIT_MEASURES + (CHECK,)


#%% one session
def full_depth_counts(row):
    # the split of analyse_up_reliability_split.py with the ctrl halves holding half of all ctrl
    # trials; the same permutations are drawn, so the stim halves are the ones already used
    coords, grids, ctrl_frames, events, keep = session_inputs(row)
    stim_frames = events.onset_frame.to_numpy(dtype=int)
    response_start = 60 + int(round(row.max_stim_duration_s * comparison.SAMP_FREQ)) + 1
    traces = np.load(SESSION_ROOT / row.session / 'single_trial_regression' / 'dff_corrected_dlight.npy',
                     mmap_mode='r')
    traces = np.asarray(traces).reshape(comparison.GRID_N ** 2, -1)[grids[keep]]
    frame_mask = comparison.build_stim_mask(events, traces.shape[1])

    def ctrl_call(frames):
        return up_call(quantify_grid_response(traces, frames, n_shuffle=N_SHUFFLE, seed=SEED))

    def stim_call(frames):
        return up_call(stimulation_test(traces, frames, frame_mask, response_start))

    n_ctrl, n_stim = len(ctrl_frames) // 2, len(stim_frames) // 2
    rng = np.random.RandomState(SEED)
    counts = []
    for split in range(N_SPLITS):
        ctrl, stim = rng.permutation(ctrl_frames), rng.permutation(stim_frames)
        counts.append(dict(split=split, pair='ctrl_ctrl', n_a=n_ctrl, n_b=n_ctrl,
                           **pair_counts(ctrl_call(ctrl[:n_ctrl]), ctrl_call(ctrl[n_ctrl:2 * n_ctrl]))))
        counts.append(dict(split=split, pair='stim_stim', n_a=n_stim, n_b=n_stim,
                           **pair_counts(stim_call(stim[:n_stim]), stim_call(stim[n_stim:2 * n_stim]))))
    counts.append(dict(split=0, pair='ctrl_stim', n_a=len(ctrl_frames), n_b=len(stim_frames),
                       **pair_counts(ctrl_call(ctrl_frames), stim_call(stim_frames))))
    counts = pd.DataFrame(counts)
    counts.insert(0, 'rec_id', row.session)
    counts.insert(1, 'animal', row.animal)
    counts.insert(2, 'n_acr', int(keep.sum()))
    return counts


def session_measures(counts):
    first = counts.iloc[0]
    result = dict(rec_id=first.rec_id, animal=first.animal, n_acr=first.n_acr,
                  **split_measures(counts, first.n_acr))
    for pair, split in counts.groupby('pair'):
        result[f'{pair}_amplitude_rho'] = split.amplitude_rho.mean()
    return result


def per_session(counts):
    return pd.DataFrame([session_measures(group) for _, group in counts.groupby('rec_id', sort=False)])


#%% figure and report
def make_figure(table, matched, path):
    figure, axes = plt.subplots(1, len(MEASURES), figsize=(12.4, 3.6))
    for axis, (measure, ylabel) in zip(axes, MEASURES):
        columns = [f'{pair}_{measure}' for pair, _, _ in PAIRS]
        axis.plot(range(3), table[columns].to_numpy().T, color='0.8', linewidth=0.6)
        axis.plot(range(3), table[columns].median(), 'ko-', linewidth=2, label='all trials')
        axis.plot(range(3), matched[columns].median(), 'o--', color='C3', markerfacecolor='white',
                  label='trial-matched')
        if measure != 'up_in_b':
            axis.axhline(1 if measure == 'overlap_ratio' else 0, color='0.5', linestyle=':',
                         linewidth=0.8)
        axis.set_xticks(range(3), ['ctrl-ctrl', 'ctrl-stim', 'stim-stim'])
        axis.set_xlim(-0.3, 2.3)
        axis.set_ylabel(ylabel)
        axis.spines[['top', 'right']].set_visible(False)
    axes[0].legend(frameon=False, fontsize=8)
    figure.tight_layout()
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)


def append_log(table, matched, counts):
    sets = counts.drop_duplicates(['rec_id', 'pair']).set_index(['pair', 'rec_id'])
    ctrl_half, stim_half = sets.loc['ctrl_ctrl'].n_a, sets.loc['stim_stim'].n_a
    ctrl_all, stim_all = sets.loc['ctrl_stim'].n_a, sets.loc['ctrl_stim'].n_b
    sizes = [f'{values.median():g} ({values.min()} to {values.max()})'
             for values in (ctrl_half, stim_half, ctrl_all, stim_all)]
    lines = [
        '', '## 11 December 2026: stim-session reliability at full depth', '',
        f'{comparison.EXCLUSION_NOTE} The {len(table)} kept sessions ({table.animal.nunique()} '
        f'animals) and their {table.n_acr.sum()} valid ACRs. Ctrl vs ctrl now splits all unique '
        f'ctrl onsets into two disjoint halves (floor(n/2) each, median and range {sizes[0]} '
        f'trials, {N_SPLITS} splits); stim vs stim is the same {N_SPLITS} splits of the stim events '
        f'as before ({sizes[1]} events per set), so its values repeat exactly; ctrl vs stim is one '
        f'comparison of all ctrl trials ({sizes[2]}) with all stimulation events ({sizes[3]}). The '
        f'Up tests, shuffles and seed {SEED} are unchanged. The trial-matched sets held one stim '
        f'half each, ctrl sets included.', '',
    ]
    for measure, label in MEASURES:
        parts = []
        for pair, _, _ in PAIRS:
            column = f'{pair}_{measure}'
            parts.append(f'{pair.replace("_", " vs ")} {spread(table[column])}, '
                         f'n={table[column].count()} (trial-matched {spread(matched[column])}, '
                         f'n={matched[column].count()})')
        lines.append(f'{label}, median [IQR] across sessions: {"; ".join(parts)}.')
    lines += ['', 'Figure: figures/dlight_hotspots/up_reliability_full_depth.png. Per session: '
              'outputs/da_hotspots/up_reliability_full_depth.csv; per-split counts: '
              'outputs/da_hotspots/up_reliability_full_depth_counts.csv.', '']
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'up_reliability_full_depth.csv'
    counts_output = OUTPUT_ROOT / 'up_reliability_full_depth_counts.csv'
    figure = FIGURE_ROOT / 'up_reliability_full_depth.png'
    for path in (output, counts_output, figure):
        if path.exists():
            raise FileExistsError(path)
    valid = pd.read_csv(OUTPUT_ROOT / 'stim_sessions_valid.csv').set_index('rec_id')
    sessions = comparison.final_sessions()
    sessions = sessions.loc[sessions.session.isin(valid.index)]
    assert len(sessions) == len(valid)
    counts = []
    with ProcessPoolExecutor(max_workers=6, initializer=threadpool_limits, initargs=(1,)) as pool:
        jobs = [pool.submit(full_depth_counts, row) for _, row in sessions.iterrows()]
        for job in jobs:
            counts.append(job.result())
            print(f'{counts[-1].rec_id.iloc[0]}: {counts[-1].n_acr.iloc[0]} valid ACRs', flush=True)
    counts = pd.concat(counts, ignore_index=True)

    # the stim halves and the test on all stim events must come back as already saved
    saved = pd.read_csv(OUTPUT_ROOT / 'up_reliability_split_counts_valid.csv')
    columns = ['n_up_a', 'n_up_b', 'n_other_a', 'both', 'other_up', 'amplitude_rho']
    again, before = [frame.loc[frame.pair.eq('stim_stim')].set_index(['rec_id', 'split'])
                     .sort_index()[columns] for frame in (counts, saved)]
    assert again.index.equals(before.index)
    assert np.allclose(again.to_numpy(float), before.to_numpy(float))
    whole = counts.loc[counts.pair.eq('ctrl_stim')].set_index('rec_id')
    assert np.array_equal(whole.n_acr.to_numpy(), valid.loc[whole.index, 'n_valid'].to_numpy())
    assert np.allclose(100 * whole.n_up_b / whole.n_acr, valid.loc[whole.index, 'dlight_stim_up_pct'])

    table, matched = per_session(counts), per_session(saved)
    assert np.allclose(matched.set_index('rec_id').ctrl_ctrl_normalised_overlap,
                       valid.loc[matched.rec_id, 'ctrl_ctrl_normalised_overlap'], equal_nan=True)
    counts.to_csv(counts_output, index=False)
    table.to_csv(output, index=False)
    make_figure(table, matched, figure)
    append_log(table, matched, counts)


if __name__ == '__main__':
    main()
