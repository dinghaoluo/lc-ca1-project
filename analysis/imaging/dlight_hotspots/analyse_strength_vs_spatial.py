'''
Created on Wed Dec 9 2026

relate the stim minus ctrl ACR-mean dLight response to the spatial measures of stim recruitment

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
from scipy.stats import pearsonr, spearmanr
from threadpoolctl import threadpool_limits

import compare_ctrl_stim_dlight as comparison
from amplitude_ctrl_stim import stim_amplitude
from analyse_axon_response_vs_up import EXACT_P_NOTE, event_response, spearman_test, spearman_text
from grid_response_test import align_trials, keep_aligned_trials, trial_amplitudes
from plot_panel_mean_shift_v2 import star_code
from up_fraction_ctrl_stim import N_DRAWS, SEED, SESSION_ROOT, window_mean

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
MEASURES    = (('up_pct_change', 'Stim minus ctrl % Up ACRs'),
               ('amplitude_change', 'Stim minus ctrl amplitude, ctrl-Up ACRs'),
               ('other_to_up', 'Fraction of ctrl-Other ACRs Up in stim'),
               ('up_to_other', 'Fraction of ctrl-Up ACRs Other in stim'),
               ('map_r', 'Ctrl-stim response map r'))
CHECK       = ('map_rho', 'Ctrl-stim response map Spearman rho')


#%% ctrl map and ACR-mean response
def largest_robust_z(values):
    deviation = np.abs(values - np.median(values))
    return deviation.max() / (1.4826 * np.median(deviation))


def ctrl_map(traces, frames, draws=None):
    # the trial amplitudes of quantify_grid_response, without its shuffles
    trial_amplitude = trial_amplitudes(keep_aligned_trials(align_trials(traces, frames))[0])[0]
    if draws is None:
        return window_mean(trial_amplitude)
    return window_mean(window_mean(trial_amplitude[:, draws]))


def session_row(row, saved_response):
    recname = row.session
    folder = SESSION_ROOT / recname
    labels = pd.read_parquet(folder / f'{recname}_per_acr_trial.parquet')
    coords = labels[['grid_y', 'grid_x']].drop_duplicates().to_numpy(dtype=int)
    grids = coords[:, 0] * comparison.GRID_N + coords[:, 1]
    ctrl = labels.loc[labels.condition.eq('ctrl'), ['trial_index', 'onset_frame']].drop_duplicates()
    ctrl_frames = ctrl.onset_frame.to_numpy(dtype=int)
    events = comparison.load_events(recname)
    stim_frames = events.onset_frame.to_numpy(dtype=int)
    response_start = 60 + int(round(row.max_stim_duration_s * comparison.SAMP_FREQ)) + 1
    regression = folder / 'single_trial_regression'

    corrected = np.load(regression / 'corrected_dlight_trace.npy', mmap_mode='r')
    corrected = corrected.reshape(comparison.GRID_N ** 2, -1)[grids]
    trace = comparison.percentile_dff_cpu(np.nanmean(corrected, axis=0)[None, :])[0]
    stim_response = event_response(trace, stim_frames, row.max_stim_duration_s)
    assert np.isclose(stim_response, saved_response)
    # the draws of plot_panel_lc_stim_v2.py, 20 of the stim event count from each ctrl half
    rng = np.random.RandomState(SEED)
    halves = np.array_split(rng.permutation(ctrl.onset_frame.drop_duplicates().to_numpy(dtype=int)), 2)
    draws = [half[rng.choice(len(half), len(stim_frames), replace=False)]
             for half in halves for _ in range(N_DRAWS)]
    # window at [0, 1) s after run onset, as the ctrl amplitude there
    ctrl_response = np.mean([event_response(trace, frames, 0) for frames in draws])

    traces = np.load(regression / 'dff_corrected_dlight.npy', mmap_mode='r')
    traces = np.asarray(traces).reshape(comparison.GRID_N ** 2, -1)[grids]
    rng = np.random.RandomState(SEED)
    map_draws = np.array([rng.choice(len(ctrl_frames), len(stim_frames), replace=False)
                          for _ in range(N_DRAWS)])
    ctrl_values = ctrl_map(traces, ctrl_frames, map_draws)
    stim_values = stim_amplitude(traces, stim_frames,
                                 comparison.build_stim_mask(events, traces.shape[1]), response_start)
    finite = np.isfinite(ctrl_values) & np.isfinite(stim_values)
    ctrl_values, stim_values = ctrl_values[finite], stim_values[finite]
    map_r = pearsonr(ctrl_values, stim_values)[0]
    # the Pearson r once the ACR that moves it most is left out
    without_one = [pearsonr(np.delete(ctrl_values, acr), np.delete(stim_values, acr))[0]
                   for acr in range(len(ctrl_values))]
    return dict(rec_id=recname, animal=row.animal, n_acr=len(grids), n_stim_events=len(stim_frames),
                stim_response=stim_response, ctrl_response=ctrl_response,
                strength=stim_response - ctrl_response, n_map_acr=len(ctrl_values), map_r=map_r,
                map_r_without_one=without_one[np.argmax(np.abs(np.subtract(without_one, map_r)))],
                map_rho=spearmanr(ctrl_values, stim_values)[0],
                ctrl_map_largest_z=largest_robust_z(ctrl_values),
                stim_map_largest_z=largest_robust_z(stim_values))


#%% figure and report
def make_figure(table, path):
    figure, axes = plt.subplots(2, 3, figsize=(10.5, 6.6))
    colours = {animal: f'C{i}' for i, animal in enumerate(sorted(table.animal.unique()))}
    for axis, (measure, ylabel) in zip(axes.flat, MEASURES):
        finite = table.dropna(subset=['strength', measure])
        for animal, group in finite.groupby('animal'):
            axis.scatter(group.strength, group[measure], s=18, color=colours[animal], label=animal)
        _, pvalue = spearman_test(finite.strength, finite[measure])
        axis.text(0.5, 1.03, star_code(pvalue), transform=axis.transAxes, ha='center')
        axis.set_xlabel('Stim minus ctrl ACR-mean response')
        axis.set_ylabel(ylabel, fontsize=9)
        axis.spines[['top', 'right']].set_visible(False)
    handles, names = axes.flat[0].get_legend_handles_labels()
    axes.flat[-1].legend(handles, names, frameon=False, loc='center')
    axes.flat[-1].axis('off')
    figure.tight_layout()
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)


def append_log(table):
    low, median, high = np.percentile(table.strength, [25, 50, 75])
    lines = [
        '', '## 9 December 2026: stimulation strength against the spatial measures', '',
        f'{comparison.EXCLUSION_NOTE} Strength is the stim minus ctrl response of the ACR-mean '
        f'dLight trace of analyse_axon_response_vs_up.py (corrected fluorescence averaged over the '
        f'ACRs, then dF/F with percentile_dff_cpu). The stim value is the saved one: per event the '
        f'mean over [0, 1) s after the longest stimulation of the session ends minus the mean over '
        f'[-1, 0) s before onset, then the median over events; the recomputed value matches the '
        f'saved one in every session. The ctrl value applies the same function to run onsets with '
        f'the response window at [0, 1) s after onset, the windows of the ctrl amplitude in '
        f'plot_panel_lc_stim_v2.py, in each of that script\'s {2 * N_DRAWS} draws ({N_DRAWS} of the '
        f'stim event count from each ctrl half, RandomState({SEED})), and averages the draws; both '
        f'conditions thus take the median of the same trace over equal numbers of trials. The '
        f'spatial measures are the stim minus ctrl % Up (up_fraction_ctrl_stim.csv), the stim '
        f'minus ctrl median amplitude of the held-out ctrl-Up ACRs '
        f'(amplitude_ctrl_stim_dlight_up.csv), the fraction of ctrl-Other ACRs Up in stim and the '
        f'fraction of ctrl-Up ACRs Other in stim (one minus the ctrl-Up fraction Up in stim; both '
        f'from ctrl_stim_up_overlap.csv), and the Pearson r across ACRs between the ctrl map, each '
        f'ACR\'s mean amplitude over the {N_DRAWS} equal-number ctrl draws of '
        f'up_fraction_ctrl_stim.py, and the stim map, its mean amplitude over all stim events. '
        f'{EXACT_P_NOTE}', '',
        f'Strength: median={median:.3g}, IQR [{low:.3g}, {high:.3g}], above 0 in '
        f'{(table.strength > 0).sum()}; stim response median={table.stim_response.median():.3g}, '
        f'ctrl response median={table.ctrl_response.median():.3g}; n={len(table)} sessions, '
        f'n={table.animal.nunique()} animals.',
    ]
    lines += [f'Strength against {label[0].lower()}{label[1:]}: '
              + spearman_text(table, 'strength', measure) for measure, label in MEASURES]
    shift = (table.map_r - table.map_r_without_one).abs()
    worst = table.loc[shift.idxmax()]
    lines += [
        '',
        f'The per-ACR dF/F maps hold a few ACRs far outside the rest: the largest ACR of a session '
        f'sits a median of {table.ctrl_map_largest_z.median():.3g} robust SDs (1.4826 x MAD) from '
        f'the session median in the ctrl map (range {table.ctrl_map_largest_z.min():.3g} to '
        f'{table.ctrl_map_largest_z.max():.3g}) and {table.stim_map_largest_z.median():.3g} in the '
        f'stim map (range {table.stim_map_largest_z.min():.3g} to '
        f'{table.stim_map_largest_z.max():.3g}). Leaving out the single ACR that moves it most '
        f'shifts the Pearson map r by more than 0.2 in {(shift > 0.2).sum()} of {len(table)} '
        f'sessions; in {worst.rec_id} it goes from {worst.map_r:.3g} over {worst.n_map_acr} ACRs '
        f'to {worst.map_r_without_one:.3g}, with Spearman rho {worst.map_rho:.3g}. I added the '
        f'Spearman map rho as a check after seeing this.',
        f'Strength against {CHECK[1][0].lower()}{CHECK[1][1:]}: '
        + spearman_text(table, 'strength', CHECK[0]),
    ]
    lines += ['', 'Figure: figures/dlight_hotspots/strength_vs_spatial.png.',
              'Per-session results: outputs/da_hotspots/strength_vs_spatial.csv.', '']
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'strength_vs_spatial.csv'
    figure = FIGURE_ROOT / 'strength_vs_spatial.png'
    for path in (output, figure):
        if path.exists():
            raise FileExistsError(path)
    fraction = pd.read_csv(OUTPUT_ROOT / 'up_fraction_ctrl_stim.csv').set_index('rec_id')
    amplitude = pd.read_csv(OUTPUT_ROOT / 'amplitude_ctrl_stim_dlight_up.csv')
    amplitude = amplitude.loc[amplitude.channel.eq('dlight')].set_index('rec_id')
    overlap = pd.read_csv(OUTPUT_ROOT / 'ctrl_stim_up_overlap.csv').set_index('rec_id')
    saved = pd.read_csv(OUTPUT_ROOT / 'axon_response_vs_up.csv').set_index('rec_id')
    rows = []
    for _, row in comparison.final_sessions().iterrows():
        rows.append(session_row(row, saved.loc[row.session, 'axon_response']))
        print(f'{row.session}: strength {rows[-1]["strength"]:.3g}, map r '
              f'{rows[-1]["map_r"]:.3g}', flush=True)
    table = pd.DataFrame(rows)
    sessions = table.rec_id
    table['up_pct_change'] = fraction.dlight_stim_minus_ctrl_pp.reindex(sessions).to_numpy()
    table['amplitude_change'] = (amplitude.median_stim - amplitude.median_ctrl) \
        .reindex(sessions).to_numpy()
    table['other_to_up'] = overlap.ctrl_other_stim_up_fraction.reindex(sessions).to_numpy()
    table['up_to_other'] = 1 - overlap.ctrl_up_stim_up_fraction.reindex(sessions).to_numpy()
    table.to_csv(output, index=False)
    make_figure(table, figure)
    append_log(table)


if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
