# -*- coding: utf-8 -*-
'''Created on Fri Dec 04 18:00:00 2026

plot paired ctrl and stimulation dLight hotspot summaries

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
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
import project_paths as pp
import amplitude_ctrl_stim_split as split
import amplitude_ctrl_stim as amplitudes
from grid_response_test import classify_up, quantify_grid_response
OUT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIG = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT

#%% analysis
def session_summary(row):
    recname = row.session
    folder = split.SESSION_ROOT / recname
    labels = pd.read_parquet(folder / f'{recname}_per_acr_trial.parquet')
    coords = labels[['grid_y', 'grid_x']].drop_duplicates().to_numpy(int)
    grids = coords[:, 0] * amplitudes.comparison.GRID_N + coords[:, 1]
    ctrl = labels.loc[labels.condition.eq('ctrl'), 'onset_frame'].drop_duplicates().to_numpy(int)
    events = amplitudes.comparison.load_events(recname)
    stim_frames = events.onset_frame.to_numpy(int)
    start = 60 + int(round(row.max_stim_duration_s * amplitudes.comparison.SAMP_FREQ)) + 1
    rng = np.random.RandomState(split.SEED)
    halves = np.array_split(rng.permutation(ctrl), 2)
    draws = [np.array([rng.choice(len(half), len(stim_frames), replace=False)
                       for _ in range(split.N_DRAWS)]) for half in halves]
    dlight = np.load(folder / 'single_trial_regression' / 'dff_corrected_dlight.npy', mmap_mode='r')
    red = np.load(folder / 'single_trial_regression' / 'dff_red.npy', mmap_mode='r')
    dlight = dlight.reshape(amplitudes.comparison.GRID_N ** 2, -1)[grids]
    red = red.reshape(amplitudes.comparison.GRID_N ** 2, -1)[grids]
    memberships = []
    held_dlight = []
    held_red = []
    for half, selected in zip(halves, draws):
        tested = quantify_grid_response(dlight, half, n_shuffle=split.N_SHUFFLE, seed=split.SEED)
        up, _ = classify_up(tested['amplitude'], tested['effect_size'], tested['shuffle_amplitude'], np.zeros(len(grids), bool))
        memberships.append(up)
        held_dlight.append(split.window_mean(split.window_mean(tested['trial_amplitude'][:, selected])))
        tested_red = quantify_grid_response(red, half, n_shuffle=split.N_SHUFFLE, seed=split.SEED)
        held_red.append(split.window_mean(split.window_mean(tested_red['trial_amplitude'][:, selected])))
    mask = amplitudes.comparison.build_stim_mask(events, dlight.shape[1])
    stim_dlight = amplitudes.stim_amplitude(dlight, stim_frames, mask, start)
    stim_red = amplitudes.stim_amplitude(red, stim_frames, mask, start)
    membership = np.column_stack(memberships)
    result = []
    for channel, held, stim in (('dlight', held_dlight, stim_dlight), ('red', held_red, stim_red)):
        ctrl_values = split.window_mean(np.where(membership, np.column_stack(held[::-1]), np.nan))
        valid = np.isfinite(ctrl_values) & np.isfinite(stim)
        result.append(dict(rec_id=recname, animal=row.animal, channel=channel,
                           n_paired_acr=int(valid.sum()),
                           median_ctrl=np.median(ctrl_values[valid]),
                           median_stim=np.median(stim[valid])))
    return result

#%% figure and report
def star_code(pvalue):
    if pvalue >= 0.05:
        return 'n.s.'
    if pvalue < 0.0001:
        return '****'
    if pvalue < 0.001:
        return '***'
    if pvalue < 0.01:
        return '**'
    return '*'

def main():
    fraction = pd.read_csv(OUT / 'up_fraction_ctrl_stim.csv')
    fraction = fraction.loc[~fraction.rec_id.isin(amplitudes.comparison.EXCLUDED_SESSIONS)]
    rows = []
    for row in amplitudes.comparison.final_sessions().itertuples():
        rows.extend(session_summary(row))
    table = pd.DataFrame(rows)
    table.to_csv(OUT / 'amplitude_ctrl_stim_dlight_up.csv', index=False)
    panels = [fraction[['rec_id', 'animal', 'dlight_ctrl_up_pct', 'dlight_stim_up_pct']].rename(columns={'dlight_ctrl_up_pct': 'ctrl', 'dlight_stim_up_pct': 'stim'})]
    for channel in ('dlight', 'red'):
        panels.append(table.loc[table.channel.eq(channel), ['rec_id', 'animal', 'median_ctrl', 'median_stim']].rename(columns={'median_ctrl': 'ctrl', 'median_stim': 'stim'}))
    figure, axes = plt.subplots(1, 3, figsize=(9, 3.4))
    for axis, panel, ylabel in zip(axes, panels, ('dLight % Up ACRs', 'dLight response amplitude', 'Red response amplitude')):
        panel = panel.dropna()
        axis.plot([0, 1], panel[['ctrl', 'stim']].to_numpy().T, color='0.75', linewidth=0.7)
        axis.plot([0, 1], panel[['ctrl', 'stim']].median(), 'ko-', linewidth=2)
        test = wilcoxon(panel.ctrl, panel.stim)
        axis.text(0.5, 1.04, star_code(test.pvalue), transform=axis.transAxes, ha='center')
        axis.set_xticks([0, 1], ['ctrl', 'stim'])
        axis.set_ylabel(ylabel)
        axis.spines[['top', 'right']].set_visible(False)
    figure.tight_layout()
    FIG.mkdir(parents=True, exist_ok=True)
    figure.savefig(FIG / 'panel_lc_stim_v2.png', dpi=200, facecolor='white')
    plt.close(figure)
    lines = ['', '## 4 December 2026: ctrl and stim panel v2 correction', '', 'The red amplitudes use the same dLight-defined Up ACRs as the dLight amplitudes.', '']
    for panel, label in zip(panels, ('dLight % Up ACRs', 'dLight amplitude', 'red amplitude')):
        panel = panel.dropna()
        test = wilcoxon(panel.ctrl, panel.stim)
        lines.append(f'{label}: W={test.statistic:.9g}, p={test.pvalue:.12g}; n={len(panel)} sessions, n={panel.animal.nunique()} animals.')
    lines.extend(['', 'Figure: figures/dlight_hotspots/panel_lc_stim_v2.png.', ''])
    with (OUT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))

if __name__ == '__main__':
    main()
