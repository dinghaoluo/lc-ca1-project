'''
Created on Sun Dec 13 2026

plot panel_lc_stim with the median amplitude over all valid ACRs and all trials in the middle, and the
held-out ctrl-Up amplitude as a supplementary panel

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
from scipy.stats import wilcoxon
from threadpoolctl import threadpool_limits

import compare_ctrl_stim_dlight as comparison
from amplitude_ctrl_stim import stim_amplitude
from analyse_stim_sessions_valid_acrs import paired_text, session_inputs
from grid_response_test import align_trials, keep_aligned_trials, trial_amplitudes
from plot_panel_lc_stim_v2 import star_code
from up_fraction_ctrl_stim import SESSION_ROOT

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT


#%% one session
def session_amplitude(row):
    coords, grids, ctrl_frames, events, keep = session_inputs(row)
    stim_frames = events.onset_frame.to_numpy(dtype=int)
    response_start = 60 + int(round(row.max_stim_duration_s * comparison.SAMP_FREQ)) + 1
    traces = np.load(SESSION_ROOT / row.session / 'single_trial_regression' / 'dff_corrected_dlight.npy',
                     mmap_mode='r')
    traces = np.asarray(traces).reshape(comparison.GRID_N ** 2, -1)[grids[keep]]
    # every ACR's mean over all of its trials, then the median over ACRs
    ctrl = np.nanmean(trial_amplitudes(keep_aligned_trials(align_trials(traces, ctrl_frames))[0])[0], axis=1)
    stim = stim_amplitude(traces, stim_frames, comparison.build_stim_mask(events, traces.shape[1]),
                          response_start)
    finite = np.isfinite(ctrl) & np.isfinite(stim)
    return dict(rec_id=row.session, animal=row.animal, n_valid=int(keep.sum()), n_acr_used=int(finite.sum()),
                n_ctrl_trials=len(ctrl_frames), n_stim_events=len(stim_frames),
                median_ctrl=np.median(ctrl[finite]), median_stim=np.median(stim[finite]))


#%% figures
def paired_panel(axis, ctrl, stim, ylabel):
    values = np.column_stack([ctrl, stim])
    axis.plot([0, 1], values.T, color='0.75', linewidth=0.7)
    axis.plot([0, 1], np.median(values, axis=0), 'ko-', linewidth=2)
    axis.text(0.5, 1.04, star_code(wilcoxon(ctrl, stim).pvalue), transform=axis.transAxes, ha='center')
    axis.set_xticks([0, 1], ['ctrl', 'stim'])
    axis.set_xlim(-0.2, 1.2)
    axis.set_ylabel(ylabel)
    axis.spines[['top', 'right']].set_visible(False)


def make_figure(table, saved, path):
    figure, axes = plt.subplots(1, 3, figsize=(9.6, 3.4))
    paired_panel(axes[0], saved.dlight_ctrl_up_pct, saved.dlight_stim_up_pct, 'dLight % Up ACRs')
    paired_panel(axes[1], table.median_ctrl, table.median_stim, 'dLight response amplitude, all ACRs')
    for animal, group in saved.groupby('animal'):
        axes[2].scatter(group.dlight_ctrl_up_pct, group.dlight_stim_up_pct, s=18, label=animal)
    axes[2].set_xlabel('Ctrl % Up ACRs')
    axes[2].set_ylabel('Stim % Up ACRs')
    axes[2].legend(frameon=False, fontsize=7)
    axes[2].spines[['top', 'right']].set_visible(False)
    figure.tight_layout()
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)


def make_supplementary(saved, path):
    figure, axis = plt.subplots(figsize=(3.2, 3.4))
    paired_panel(axis, saved.up_median_ctrl, saved.up_median_stim, 'dLight amplitude, held-out ctrl-Up ACRs')
    figure.tight_layout()
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)


#%% report
def append_log(table, saved):
    lines = [
        '', '## 13 December 2026: ctrl and stim panel with the amplitude of all valid ACRs', '',
        f'{comparison.EXCLUSION_NOTE} {len(table)} kept sessions ({table.animal.nunique()} animals), '
        f'valid ACRs. The middle panel is now the median over all valid ACRs of each ACR\'s response '
        f'amplitude averaged over every trial: ctrl, all unique run onsets (mean of [0, 1) s after onset '
        f'minus mean of [-1, 0) s); stim, all stimulation events (the 1 s from the first frame after the '
        f'longest inclusive mask minus mean of [-1, 0) s). No ACR is selected on the ctrl response, so no '
        f'split is needed. The held-out ctrl-Up amplitude of panel_lc_stim_v4.png is kept as a '
        f'supplementary panel.', '',
        f'All valid ACRs: {paired_text(table, "median_ctrl", "median_stim")}, n={len(table)}.',
        f'Held-out ctrl-Up ACRs (saved values): {paired_text(saved, "up_median_ctrl", "up_median_stim")}, '
        f'n={len(saved.dropna(subset=["up_median_ctrl", "up_median_stim"]))}.', '',
        'Figures: figures/dlight_hotspots/panel_lc_stim_v5.png and panel_lc_stim_v5_supp_held_out.png. '
        'Per session: outputs/da_hotspots/lc_stim_all_acr_amplitude.csv.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'lc_stim_all_acr_amplitude.csv'
    figure = FIGURE_ROOT / 'panel_lc_stim_v5.png'
    supplementary = FIGURE_ROOT / 'panel_lc_stim_v5_supp_held_out.png'
    for path in (output, figure, supplementary):
        if path.exists():
            raise FileExistsError(path)
    saved = pd.read_csv(OUTPUT_ROOT / 'stim_sessions_valid.csv')
    sessions = comparison.final_sessions()
    sessions = sessions.loc[sessions.session.isin(saved.rec_id)]
    assert len(sessions) == len(saved)
    with ProcessPoolExecutor(max_workers=6, initializer=threadpool_limits, initargs=(1,)) as pool:
        table = pd.DataFrame(pool.map(session_amplitude, [row for _, row in sessions.iterrows()]))
    saved = saved.set_index('rec_id').loc[table.rec_id].reset_index()
    assert np.array_equal(table.n_valid, saved.n_valid)
    assert np.array_equal(table.n_ctrl_trials, saved.n_ctrl_trials)
    # the stim amplitude over all events must come back as saved
    assert np.allclose(table.median_stim, saved.all_median_stim)
    table.to_csv(output, index=False)
    make_figure(table, saved, figure)
    make_supplementary(saved, supplementary)
    append_log(table, saved)


if __name__ == '__main__':
    main()
