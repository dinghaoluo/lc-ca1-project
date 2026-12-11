'''
Created on Fri Dec 11 2026

recompute the held-out ctrl dLight amplitude in the response window of the stimulation amplitude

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

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from threadpoolctl import threadpool_limits

import compare_ctrl_stim_dlight as comparison
from analyse_amplitude_up_other_change import session_changes
from analyse_stim_sessions_valid_acrs import session_inputs, spread
from grid_response_test import classify_up, quantify_grid_response
from up_fraction_ctrl_stim import N_DRAWS, N_SHUFFLE, SEED, SESSION_ROOT, window_mean

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT


#%% held-out ctrl amplitudes in both windows
def response_start(row):
    # first frame after the longest inclusive stimulation mask, as for the stim amplitude
    return 60 + int(round(row.max_stim_duration_s * comparison.SAMP_FREQ)) + 1


def held_out_ctrl(traces, ctrl_frames, n_events, start):
    # held_out_acrs in analyse_amplitude_up_other_change.py, with the amplitude also taken in
    # [start, start + 30); the Up groups stay those of the [0, 1) s test
    rng = np.random.RandomState(SEED)
    halves = np.array_split(rng.permutation(ctrl_frames), 2)
    draws = [np.array([rng.choice(len(half), n_events, replace=False) for _ in range(N_DRAWS)])
             for half in halves]
    memberships, held = [], {'original': [], 'matched': []}
    for half, selected in zip(halves, draws):
        tested = quantify_grid_response(traces, half, n_shuffle=N_SHUFFLE, seed=SEED)
        memberships.append(classify_up(tested['amplitude'], tested['effect_size'],
                                       tested['shuffle_amplitude'],
                                       np.zeros(len(traces), dtype=bool))[0])
        aligned = tested['aligned']
        trials = {'original': tested['trial_amplitude'],
                  'matched': window_mean(aligned[:, :, start:start + 30])
                             - window_mean(aligned[:, :, 30:60])}
        for window, amplitude in trials.items():
            held[window].append(window_mean(window_mean(amplitude[:, selected])))
    membership = np.column_stack(memberships)
    result = {}
    for window, values in held.items():
        swapped = np.column_stack(values[::-1])
        result[window] = dict(ctrl_up=window_mean(np.where(membership, swapped, np.nan)),
                              ctrl_other=window_mean(np.where(~membership, swapped, np.nan)),
                              ctrl_all=window_mean(swapped))
    return result


def session_result(row, saved):
    coords, grids, ctrl_frames, events, keep = session_inputs(row)
    traces = np.load(SESSION_ROOT / row.session / 'single_trial_regression' / 'dff_corrected_dlight.npy',
                     mmap_mode='r')
    traces = np.asarray(traces).reshape(comparison.GRID_N ** 2, -1)[grids[keep]]
    held = held_out_ctrl(traces, ctrl_frames, len(events), response_start(row))
    # the saved held-out table gives the stim amplitude and checks the [0, 1) s values
    acrs = pd.DataFrame(coords[keep], columns=['grid_y', 'grid_x']).merge(
        saved, on=['grid_y', 'grid_x'], how='left', validate='one_to_one')
    for name, values in held['original'].items():
        assert np.allclose(values, acrs[name], equal_nan=True), f'{row.session}: {name}'

    result = dict(rec_id=row.session, animal=row.animal, response_start=response_start(row))
    for window, values in held.items():
        changes = session_changes(acrs.assign(**values))
        for group in ('up', 'other', 'all'):
            result[f'{group}_n_acr'] = changes[f'{group}_n_acr']
            result[f'{group}_median_ctrl_{window}'] = changes[f'{group}_median_ctrl']
            result[f'{group}_median_stim'] = changes[f'{group}_median_stim']
    return result


#%% report
def test_text(table, ctrl):
    paired = table.dropna(subset=[ctrl, 'up_median_stim'])
    test = wilcoxon(paired[ctrl], paired.up_median_stim)
    return (f'ctrl {spread(paired[ctrl])}, stim {spread(paired.up_median_stim)}, stim above ctrl in '
            f'{(paired.up_median_stim > paired[ctrl]).sum()} of {len(paired)}, W={test.statistic:.6g}, '
            f'p={test.pvalue:.3g}')


def append_log(table):
    starts = table.response_start.value_counts().sort_index()
    start_text = ' and '.join(f'frame {start} ({(start - 60) / comparison.SAMP_FREQ:.3g} s after '
                              f'onset) in {count}' for start, count in starts.items())
    change = table.up_median_ctrl_matched - table.up_median_ctrl_original
    lines = [
        '', '## 11 December 2026: ctrl amplitude in the stimulation window', '',
        'The windows of the amplitude panel of panel_lc_stim_v4.png: ctrl, mean of [0, 1) s after '
        'run onset minus mean of [-1, 0) s (frames 60:90 and 30:60 of the [-2, +4) s alignment); '
        'stim, mean of the 1 s from the first frame after the longest inclusive stimulation mask '
        'minus mean of [-1, 0) s before stimulation onset. Over the '
        f'{len(table)} kept sessions that start is {start_text}.', '',
        'The held-out ctrl amplitude is now also taken in the stim window, from run onset, with '
        'the same baseline. The Up groups are still those of the [0, 1) s test, the halves and '
        'the 20 draws are unchanged, and the [0, 1) s values reproduce the saved held-out table. '
        f'Median across sessions of the ctrl-Up medians, [0, 1) s window: '
        f'{test_text(table, "up_median_ctrl_original")}.',
        f'Stim window: {test_text(table, "up_median_ctrl_matched")}. Matched minus [0, 1) s ctrl '
        f'median per session: {spread(change)}.', '',
        'Per session: outputs/da_hotspots/ctrl_window_matched.csv.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'ctrl_window_matched.csv'
    if output.exists():
        raise FileExistsError(output)
    valid = pd.read_csv(OUTPUT_ROOT / 'stim_sessions_valid.csv').set_index('rec_id')
    saved = pd.read_csv(OUTPUT_ROOT / 'held_out_acr_amplitudes.csv')
    sessions = comparison.final_sessions()
    sessions = sessions.loc[sessions.session.isin(valid.index)]
    assert len(sessions) == len(valid)
    with ProcessPoolExecutor(max_workers=6, initializer=threadpool_limits, initargs=(1,)) as pool:
        jobs = [pool.submit(session_result, row, saved.loc[saved.rec_id.eq(row.session)])
                for _, row in sessions.iterrows()]
        table = pd.DataFrame([job.result() for job in jobs])
    # the [0, 1) s medians and the stim medians must be those of the panel
    panel = valid.loc[table.rec_id]
    assert np.allclose(table.up_median_ctrl_original, panel.up_median_ctrl)
    assert np.allclose(table.up_median_stim, panel.up_median_stim)
    table.to_csv(output, index=False)
    append_log(table)


if __name__ == '__main__':
    main()
