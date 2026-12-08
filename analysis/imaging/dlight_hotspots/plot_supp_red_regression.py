'''
Created on Tue Dec 8 2026

plot raw dLight, red and corrected dLight around stimulation for the dLight-defined Up ACRs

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

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import amplitude_ctrl_stim_split as split
import compare_ctrl_stim_dlight as comparison
from amplitude_ctrl_stim import stim_amplitude
from grid_response_test import align_trials, classify_up, quantify_grid_response

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
TIME        = (np.arange(180) - 60) / comparison.SAMP_FREQ
CHANNELS    = ('Raw dLight', 'Red', 'Corrected dLight')


#%% traces
def example_sessions():
    amplitude = pd.read_csv(OUTPUT_ROOT / 'amplitude_ctrl_stim_dlight_up.csv')
    amplitude = amplitude.loc[~amplitude.rec_id.isin(comparison.EXCLUDED_SESSIONS)]
    ranked = amplitude.loc[amplitude.channel.eq('dlight')] \
        .sort_values('n_paired_acr', ascending=False, kind='stable')
    # the sessions with the most dLight-defined Up ACRs, one per animal
    return ranked.drop_duplicates('animal').head(3)


def session_traces(row, n_expected):
    recname = row.session
    folder = split.SESSION_ROOT / recname
    labels = pd.read_parquet(folder / f'{recname}_per_acr_trial.parquet')
    coords = labels[['grid_y', 'grid_x']].drop_duplicates().to_numpy(dtype=int)
    grids = coords[:, 0] * comparison.GRID_N + coords[:, 1]
    ctrl_frames = labels.loc[labels.condition.eq('ctrl'), 'onset_frame'].drop_duplicates() \
        .to_numpy(dtype=int)
    events = comparison.load_events(recname)
    stim_frames = events.onset_frame.to_numpy(dtype=int)
    response_start = 60 + int(round(row.max_stim_duration_s * comparison.SAMP_FREQ)) + 1
    # the ctrl halves of panel_lc_stim_v2.py
    halves = np.array_split(np.random.RandomState(split.SEED).permutation(ctrl_frames), 2)

    with np.load(folder / f'{recname}_raw_traces.npz') as raw:
        original = raw['original_dlight'].reshape(comparison.GRID_N ** 2, -1)[grids]
    # the ACRs are the grids whose corrected and red traces went through percentile_dff_cpu
    # together, so the raw dF/F gets its outlier threshold from the same grids
    channels = [comparison.percentile_dff_cpu(original)]
    for filename in ('dff_red.npy', 'dff_corrected_dlight.npy'):
        traces = np.load(folder / 'single_trial_regression' / filename, mmap_mode='r')
        channels.append(np.asarray(traces.reshape(comparison.GRID_N ** 2, -1)[grids]))
    corrected = channels[2]

    up = []
    for half in halves:
        tested = quantify_grid_response(corrected, half, n_shuffle=split.N_SHUFFLE,
                                        seed=split.SEED)
        up.append(classify_up(tested['amplitude'], tested['effect_size'],
                              tested['shuffle_amplitude'], np.zeros(len(grids), dtype=bool))[0])
    up = np.column_stack(up)
    frame_mask = comparison.build_stim_mask(events, corrected.shape[1])
    stim = stim_amplitude(corrected, stim_frames, frame_mask, response_start)
    selected = up.any(axis=1) & np.isfinite(stim)
    assert selected.sum() == n_expected

    traces = {}
    for name, channel in zip(CHANNELS, channels):
        # each ACR's ctrl trace comes from the half opposite the one that called it Up
        held = np.stack([np.nanmean(align_trials(channel[selected], half), axis=1)
                         for half in halves[::-1]], axis=1)
        traces[name] = (np.nanmean(np.where(up[selected][:, :, None], held, np.nan), axis=1),
                        np.nanmean(align_trials(channel[selected], stim_frames), axis=1))
    return dict(rec_id=recname, animal=row.animal, n_acr=int(selected.sum()),
                n_ctrl=len(ctrl_frames), n_stim=len(stim_frames),
                max_duration_s=row.max_stim_duration_s, response_start=response_start,
                traces=traces)


def responses(result):
    start = result['response_start']
    values = {}
    for name, (ctrl, stim) in result['traces'].items():
        values[name] = (
            np.nanmedian(np.nanmean(ctrl[:, 60:90], axis=1) - np.nanmean(ctrl[:, 30:60], axis=1)),
            np.nanmedian(np.nanmean(stim[:, start:start + 30], axis=1)
                         - np.nanmean(stim[:, 30:60], axis=1)))
    return values


#%% figure and report
def bands(values):
    # each ACR relative to its own [-1, 0) s, the baseline of the amplitudes
    values = values - np.nanmean(values[:, 30:60], axis=1, keepdims=True)
    return np.nanpercentile(values, [25, 50, 75], axis=0)


def make_figure(results, path):
    figure, axes = plt.subplots(len(results), 3, figsize=(9, 2.6 * len(results)), sharex=True,
                                squeeze=False)
    for row_axes, result in zip(axes, results):
        row_axes[2].sharey(row_axes[0])
        for axis, name in zip(row_axes, CHANNELS):
            axis.axvspan(0, result['max_duration_s'], color='0.92', linewidth=0)
            for values, colour, label in zip(result['traces'][name], ('0.25', 'tab:blue'),
                                             ('ctrl', 'stim')):
                low, median, high = bands(values)
                axis.plot(TIME, median, color=colour, linewidth=1, label=label)
                axis.fill_between(TIME, low, high, color=colour, alpha=0.25, linewidth=0)
            axis.spines[['top', 'right']].set_visible(False)
        row_axes[0].set_ylabel(f'{result["rec_id"]}\ndF/F')
    for axis, name in zip(axes[0], CHANNELS):
        axis.set_title(name)
    for axis in axes[-1]:
        axis.set_xlabel('Time from onset (s)')
    axes[0, 0].legend(frameon=False, fontsize=8)
    figure.tight_layout()
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)


def append_log(results):
    lowest = min(((np.nanmin(bands(values)[0]), result['rec_id']) for result in results
                  for values in result['traces']['Red']))
    lines = [
        '', '## 8 December 2026: red regression supplement from the raw traces', '',
        'single_trial_regression/ keeps no uncorrected dLight, so on request the raw dLight comes '
        'from original_dlight in ctrl_stim_sessions/<session>/<session>_raw_traces.npz, before the '
        '0.2 x neuropil subtraction and the regression. I took it through percentile_dff_cpu over '
        'the ACRs of the session, the grids whose corrected and red traces made the saved dF/F, '
        'so the three channels share one dF/F definition. The ACRs plotted are the dLight-defined '
        'Up ACRs of panel_lc_stim_v2.py: Up on either half of the RandomState(42) ctrl split, on '
        'corrected dLight, with a finite stim amplitude; the counts reproduce n_paired_acr of '
        'amplitude_ctrl_stim_dlight_up.csv. Each ACR\'s ctrl trace is the mean over the half '
        'opposite the one that called it Up, as for the held-out ctrl amplitudes, and its stim '
        'trace the mean over all stimulation events; NaN frames (stimulation mask and outlier '
        'filter) are left out of the means. The figure shows the median and interquartile range '
        'across ACRs, ctrl aligned to run onset and stim to stimulation onset, with the longest '
        'stimulation shaded. I first took the mean and SEM across ACRs, but in A126i-20250606-01 '
        'a few ACRs with a raw or red baseline near zero pushed the mean raw dLight ctrl response '
        'to about -17900 dF/F, so the median, the statistic of the amplitude panels, replaced it '
        'before I looked at any trace. In the first plot of that session the dF/F of these ACRs '
        'sat well above zero (medians near 1 to 2) and spread widely across ACRs, which hid the '
        'responses, so each ACR is now plotted minus its own mean over [-1, 0) s, the baseline of '
        'the amplitudes. The dips at both edges of the stimulation gap come from the Gaussian '
        'smoothing in percentile_dff_cpu, which fills the masked frames with zeros before it runs. '
        'The examples are the three sessions with the most such ACRs, '
        'at most one per animal, chosen from the table before any trace was plotted. '
        f'Raw and corrected dLight share a y axis in each row and red has its own: the red band '
        f'reaches {lowest[0]:.3g} dF/F at isolated frames in {lowest[1]}, which flattened a shared '
        f'row in the first full figure.', '',
        'Median across ACRs of each ACR\'s response, with the windows of the amplitude panels '
        '(ctrl [0, 1) s after run onset, stim the 1 s after the longest stimulation ends, both '
        'minus [-1, 0) s), ctrl then stim:',
    ]
    for result in results:
        lines.append(f'{result["rec_id"]} ({result["animal"]}, {result["n_acr"]} ACRs, '
                     f'{result["n_ctrl"]} ctrl trials, {result["n_stim"]} stim events): '
                     + '; '.join(f'{name} {ctrl:.3g}, {stim:.3g}'
                                 for name, (ctrl, stim) in responses(result).items()) + '.')
    lines += ['', 'Figure: figures/dlight_hotspots/supp_red_regression.png.', '']
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    figure = FIGURE_ROOT / 'supp_red_regression.png'
    if figure.exists():
        raise FileExistsError(figure)
    sessions = comparison.final_sessions().set_index('session', drop=False)
    results = []
    for example in example_sessions().itertuples():
        results.append(session_traces(sessions.loc[example.rec_id], example.n_paired_acr))
        print(f'{example.rec_id}: {results[-1]["n_acr"]} Up ACRs', flush=True)
    make_figure(results, figure)
    append_log(results)


if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
