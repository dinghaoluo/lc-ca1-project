'''
Created on Wed Dec 2 2026

relate first-lick time to single-trial dLight responses on stim and ctrl trials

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
from scipy.stats import wilcoxon
from threadpoolctl import threadpool_limits

import compare_ctrl_stim_dlight as comparison
from analyse_first_lick_continuous import safe_spearman, fisher_z, median_iqr
from behaviour_functions import interpolate_frame_gaps
from grid_response_test import align_trials, classify_up, pooled_std, quantify_grid_response
from up_fraction_ctrl_stim import window_mean, SESSION_ROOT

OUTPUT_ROOT       = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
N_SHUFFLE         = 1000
SEED              = 42
FIRST_LICK_MIN_MS = 500


#%% single-trial responses
def stimulation_trials(traces, event_frames, frame_mask, response_start):
    # same windows, mask and shifts as stimulation_response in up_fraction_ctrl_stim.py,
    # keeping every trial instead of the across-trial mean
    aligned = align_trials(traces, event_frames)
    indices = event_frames[:, None] + np.arange(-60, 120)
    inside = (indices >= 0) & (indices < traces.shape[1])
    masked = np.zeros(indices.shape, dtype=bool)
    masked[inside] = frame_mask[indices[inside]]
    aligned = np.where(masked[None, :, :], np.nan, aligned)
    keep = np.all(np.isfinite(aligned) | masked[None, :, :], axis=2)
    aligned[~keep] = np.nan
    baseline = aligned[:, :, 30:60]
    response = aligned[:, :, response_start:response_start + 30]
    change = window_mean(response) - window_mean(baseline)

    finite = np.isfinite(aligned)
    doubled = np.concatenate((np.where(finite, aligned, 0.0),
                              np.where(finite, aligned, 0.0)), axis=2)
    doubled_count = np.concatenate((finite, finite), axis=2)
    sums = np.concatenate((np.zeros((*keep.shape, 1)),
                           np.cumsum(doubled, axis=2)), axis=2)
    counts = np.concatenate((np.zeros((*keep.shape, 1), dtype=int),
                             np.cumsum(doubled_count, axis=2)), axis=2)
    rng = np.random.RandomState(SEED)
    shuffled = np.full((*keep.shape, N_SHUFFLE), np.nan)
    for start in range(0, N_SHUFFLE, 64):
        stop = min(start + 64, N_SHUFFLE)
        shifts = rng.randint(1, 180, size=(stop - start, len(event_frames)))
        means = []
        for first_frame in (30, response_start):
            first = (first_frame - shifts) % 180
            last = first + 30
            total = (np.take_along_axis(sums[:, None], last[None, :, :, None], axis=3)
                     - np.take_along_axis(sums[:, None], first[None, :, :, None], axis=3))[..., 0]
            count = (np.take_along_axis(counts[:, None], last[None, :, :, None], axis=3)
                     - np.take_along_axis(counts[:, None], first[None, :, :, None], axis=3))[..., 0]
            means.append(np.divide(total, count, out=np.full(total.shape, np.nan),
                                    where=count > 0))
        shuffled[:, :, start:stop] = np.transpose(means[1] - means[0], (0, 2, 1))
    return change, shuffled, pooled_std(baseline, response), keep


def up_acr_trials(change, shuffled, std, keep):
    amplitude = np.nanmean(change, axis=1)
    up, _ = classify_up(amplitude, amplitude / std, np.nanmean(shuffled, axis=1),
                        np.zeros(len(change), dtype=bool))
    threshold = np.nanpercentile(shuffled.reshape(len(change), -1), 95, axis=1)
    effect = np.divide(change, std[:, None], out=np.full(change.shape, np.nan),
                       where=np.isfinite(std[:, None]) & (std[:, None] != 0))
    responding = (change > threshold[:, None]) & (effect > 0.05) & keep
    valid = up[:, None] & keep & np.isfinite(change)
    count = valid.sum(axis=0)
    mean = np.divide(np.where(valid, change, 0).sum(axis=0), count,
                     out=np.full(change.shape[1], np.nan), where=count > 0)
    fraction = np.divide((responding & valid).sum(axis=0), count,
                         out=np.full(change.shape[1], np.nan), where=count > 0)
    return up, mean, fraction


#%% behaviour
def trial_licks(behaviour, trials):
    onsets = np.asarray(behaviour['run_onsets'], dtype=float)
    frames = np.asarray(behaviour['run_onset_frames'], dtype=int)
    first_lick = np.full(len(trials), np.nan)
    for i, trial in enumerate(trials):
        licks = np.asarray(behaviour['lick_times_aligned'][trial], dtype=float).reshape(-1)
        licks = licks[np.isfinite(licks) & (licks > FIRST_LICK_MIN_MS)]
        if len(licks):
            first_lick[i] = licks[0] / 1000
    # a run onset repeated from the preceding trial would time this trial's licks from the wrong run
    aligned = np.asarray([frames[trial] != -1 and (trial == 0 or onsets[trial] != onsets[trial - 1])
                          for trial in trials], dtype=bool)
    return first_lick, aligned


def stimulation_trial_indices(behaviour, events, frame_times):
    starts = np.asarray([float(statement[1]) for statement in behaviour['trial_statements']])
    # the buffered onset frame can fall just before the log line opening the stimulated trial;
    # the offset frame falls after it
    offsets = frame_times[events.offset_frame.to_numpy(dtype=int)]
    return np.searchsorted(starts, offsets, side='right') - 1


#%% one session
def session_summary(row, saved_fraction, saved_ctrl_up):
    recname = row.session
    folder = SESSION_ROOT / recname
    labels = pd.read_parquet(folder / f'{recname}_per_acr_trial.parquet')
    coords = labels[['grid_y', 'grid_x']].drop_duplicates().to_numpy(dtype=int)
    grids = coords[:, 0] * comparison.GRID_N + coords[:, 1]
    ctrl = labels.loc[labels.condition.eq('ctrl'),
                      ['trial_index', 'onset_frame']].drop_duplicates()
    ctrl_trials = ctrl.trial_index.to_numpy(dtype=int)
    ctrl_frames = ctrl.onset_frame.to_numpy(dtype=int)
    events = comparison.load_events(recname)
    stim_frames = events.onset_frame.to_numpy(dtype=int)
    response_start = 60 + int(round(row.max_stim_duration_s * comparison.SAMP_FREQ)) + 1
    traces = np.load(folder / 'single_trial_regression' / 'dff_corrected_dlight.npy', mmap_mode='r')
    traces = np.asarray(traces).reshape(comparison.GRID_N ** 2, -1)[grids]

    behaviour = comparison.load_behaviour(row)
    frame_times = np.asarray(interpolate_frame_gaps(behaviour['frame_times'], 50), dtype=float)
    assert np.array_equal(np.asarray(behaviour['run_onset_frames'], dtype=int)[ctrl_trials],
                          ctrl_frames)

    # stim trials
    frame_mask = comparison.build_stim_mask(events, traces.shape[1])
    stim_up, stim_mean, stim_fraction = up_acr_trials(
        *stimulation_trials(traces, stim_frames, frame_mask, response_start))
    assert np.isclose(100 * stim_up.mean(), saved_fraction[recname])
    stim_trials = stimulation_trial_indices(behaviour, events, frame_times)
    stimulated = np.asarray(comparison.trial_statements(behaviour))[stim_trials] != '0'
    assert len(np.unique(stim_trials[stimulated])) == stimulated.sum()
    stim_lick, stim_aligned = trial_licks(behaviour, stim_trials)
    stim_used = stimulated & stim_aligned & np.isfinite(stim_lick)
    onset_to_stim_s = (frame_times[stim_frames]
                       - np.asarray(behaviour['run_onsets'], dtype=float)[stim_trials]) / 1000
    preceding = events.preceding_trial_index_zero_based.to_numpy(dtype=float)

    # ctrl trials
    tested = quantify_grid_response(traces, ctrl_frames, n_shuffle=N_SHUFFLE, seed=SEED,
                                    return_single_trial=True)
    ctrl_up, ctrl_mean, ctrl_fraction = up_acr_trials(
        tested['trial_amplitude'], tested['shuffle_single_trial_amplitude'],
        tested['pooled_std'], tested['keep'])
    del tested
    assert ctrl_up.sum() == saved_ctrl_up[recname]
    ctrl_lick, ctrl_aligned = trial_licks(behaviour, ctrl_trials)
    ctrl_used = ctrl_aligned & np.isfinite(ctrl_lick)

    result = dict(rec_id=recname, animal=row.animal, n_acr=len(grids),
                  n_stim_events=len(events), n_stim_outside_stim_trial=int((~stimulated).sum()),
                  n_stim_not_preceding_trial=int(np.sum(stimulated & (stim_trials != preceding))),
                  n_stim_repeated_onset=int(np.sum(stimulated & ~stim_aligned)),
                  n_stim_no_first_lick=int(np.sum(stimulated & stim_aligned & ~np.isfinite(stim_lick))),
                  n_stim_trials=int(stim_used.sum()),
                  n_stim_lick_before_stim=int(np.sum(stim_used & (stim_lick < onset_to_stim_s))),
                  n_stim_up=int(stim_up.sum()),
                  median_stim_first_lick_s=float(np.median(stim_lick[stim_used])),
                  n_ctrl_available=len(ctrl_trials),
                  n_ctrl_repeated_onset=int(np.sum(~ctrl_aligned)),
                  n_ctrl_no_first_lick=int(np.sum(ctrl_aligned & ~np.isfinite(ctrl_lick))),
                  n_ctrl_trials=int(ctrl_used.sum()), n_ctrl_up=int(ctrl_up.sum()),
                  median_ctrl_first_lick_s=float(np.median(ctrl_lick[ctrl_used])))
    for condition, lick, used, measures in (
            ('stim', stim_lick, stim_used, (('mean', stim_mean), ('fraction', stim_fraction))),
            ('ctrl', ctrl_lick, ctrl_used, (('mean', ctrl_mean), ('fraction', ctrl_fraction)))):
        for key, values in measures:
            rho, n_trials = safe_spearman(lick[used], values[used])
            result.update({f'rho_{condition}_{key}': rho, f'z_{condition}_{key}': fisher_z(rho),
                           f'n_{condition}_{key}': n_trials})
    return result


#%% report
def append_log(table):
    total = table.sum(numeric_only=True)
    lines = [
        '', '## 2 December 2026: first lick on stim and ctrl trials', '',
        f'I used the {len(table)} ctrl-versus-stim sessions from {table.animal.nunique()} '
        f'animals with the dLight traces, stim events, windows and mask handling of '
        f'up_fraction_ctrl_stim.py. Stim-Up ACRs are called with all stim events and ctrl-Up '
        f'ACRs with all saved ctrl trials. On each trial I took the mean dF/F change across the '
        f'Up ACRs and the fraction of them above the 95th percentile of their own shuffled '
        f'single-trial values with effect size above 0.05. First lick is the first aligned '
        f'lick after 0.5 s, timed from the offline run onset of the behaviour trial.', '',
        f'For behaviour, a stim event belongs to the trial that contains its offset frame. The '
        f'saved preceding_trial_index could not be used for this: when the stimulation comes '
        f'before the offline run onset of its trial it names the previous, unstimulated trial, '
        f'and it is blank for tied onsets. {int(total.n_stim_events - total.n_stim_outside_stim_trial)} '
        f'of {int(total.n_stim_events)} events fell in a stimulation-method trial, one event '
        f'per trial, and {int(total.n_stim_not_preceding_trial)} of these differ from the saved '
        f'index. The other {int(total.n_stim_outside_stim_trial)} were left out. I also left out '
        f'trials whose offline run onset repeats that of the preceding trial '
        f'({int(total.n_stim_repeated_onset)} stim, {int(total.n_ctrl_repeated_onset)} ctrl) and '
        f'trials without a first lick ({int(total.n_stim_no_first_lick)} stim, '
        f'{int(total.n_ctrl_no_first_lick)} ctrl), leaving {int(total.n_stim_trials)} stim and '
        f'{int(total.n_ctrl_trials)} ctrl trials. No rewarded or stopping-trial filter was '
        f'applied. On {int(total.n_stim_lick_before_stim)} of the stim trials the first lick '
        f'came before the stimulation onset.', '',
    ]
    for condition in ('stim', 'ctrl'):
        for key, label in (('mean', 'Up-ACR mean dF/F change'),
                           ('fraction', 'fraction of Up ACRs responding')):
            finite = table.loc[np.isfinite(table[f'z_{condition}_{key}'])]
            values = finite[f'z_{condition}_{key}'].to_numpy()
            low, median, high = median_iqr(values)
            test = wilcoxon(values, alternative='two-sided')
            lines.append(
                f'{condition} trials, {label}: median rho='
                f'{finite[f"rho_{condition}_{key}"].median():.9g}, Fisher-z median={median:.9g}, '
                f'IQR [{low:.9g}, {high:.9g}]; two-sided Wilcoxon against 0 '
                f'W={test.statistic:.9g}, p={test.pvalue:.12g}; n={len(values)} sessions, '
                f'n={finite.animal.nunique()} animals.'
            )
    lines += [
        '',
        f'Median Up ACRs per session: {table.n_stim_up.median():g} stim-Up, '
        f'{table.n_ctrl_up.median():g} ctrl-Up. Median of the session median first-lick times: '
        f'{table.median_stim_first_lick_s.median():.4g} s stim, '
        f'{table.median_ctrl_first_lick_s.median():.4g} s ctrl.',
        '', 'Per-session results: outputs/da_hotspots/stim_first_lick.csv.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'stim_first_lick.csv'
    if output.exists():
        raise FileExistsError(output)
    fraction = pd.read_csv(OUTPUT_ROOT / 'up_fraction_ctrl_stim.csv')
    saved_fraction = fraction.set_index('rec_id').dlight_stim_up_pct
    amplitude = pd.read_csv(OUTPUT_ROOT / 'amplitude_ctrl_stim.csv')
    saved_ctrl_up = amplitude.loc[amplitude.channel.eq('dlight')
                                  & amplitude.group.eq('ctrl_up')].set_index('rec_id').n_valid_acr
    rows = []
    for _, row in comparison.final_sessions().iterrows():
        result = session_summary(row, saved_fraction, saved_ctrl_up)
        rows.append(result)
        print(f'{row.session}: stim trials={result["n_stim_trials"]}, '
              f'rho mean={result["rho_stim_mean"]:.6g}; ctrl trials={result["n_ctrl_trials"]}, '
              f'rho mean={result["rho_ctrl_mean"]:.6g}', flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(output, index=False)
    append_log(table)


if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
