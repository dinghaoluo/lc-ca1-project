'''
Created on Tue Dec 8 2026

plot the dLight ctrl and stim panels of panel_lc_stim_v2 without the red channel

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
import pandas as pd
from scipy.stats import wilcoxon

import compare_ctrl_stim_dlight as comparison
from plot_panel_lc_stim_v2 import star_code

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT


#%% panels
def load_panels():
    fraction = pd.read_csv(OUTPUT_ROOT / 'up_fraction_ctrl_stim.csv')
    amplitude = pd.read_csv(OUTPUT_ROOT / 'amplitude_ctrl_stim_dlight_up.csv')
    fraction = fraction.loc[~fraction.rec_id.isin(comparison.EXCLUDED_SESSIONS)]
    amplitude = amplitude.loc[~amplitude.rec_id.isin(comparison.EXCLUDED_SESSIONS)]
    up = fraction[['rec_id', 'animal', 'dlight_ctrl_up_pct', 'dlight_stim_up_pct']] \
        .rename(columns={'dlight_ctrl_up_pct': 'ctrl', 'dlight_stim_up_pct': 'stim'})
    dlight = amplitude.loc[amplitude.channel.eq('dlight'),
                           ['rec_id', 'animal', 'median_ctrl', 'median_stim']] \
        .rename(columns={'median_ctrl': 'ctrl', 'median_stim': 'stim'})
    return (('dLight % Up ACRs', up.dropna()), ('dLight response amplitude', dlight.dropna()))


def make_figure(panels, path):
    figure, axes = plt.subplots(1, 2, figsize=(6, 3.4))
    for axis, (ylabel, panel) in zip(axes, panels):
        axis.plot([0, 1], panel[['ctrl', 'stim']].to_numpy().T, color='0.75', linewidth=0.7)
        axis.plot([0, 1], panel[['ctrl', 'stim']].median(), 'ko-', linewidth=2)
        test = wilcoxon(panel.ctrl, panel.stim)
        axis.text(0.5, 1.04, star_code(test.pvalue), transform=axis.transAxes, ha='center')
        axis.set_xticks([0, 1], ['ctrl', 'stim'])
        axis.set_ylabel(ylabel)
        axis.spines[['top', 'right']].set_visible(False)
    figure.tight_layout()
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)


#%% report
def append_log(panels):
    up, dlight = panels[0][1], panels[1][1]
    no_amplitude = up.loc[~up.rec_id.isin(dlight.rec_id), 'rec_id']
    lines = [
        '', '## 8 December 2026: ctrl and stim panel v3 after the session exclusion', '',
        f'{comparison.EXCLUSION_NOTE} Both panels are re-plotted from the saved tables '
        f'(up_fraction_ctrl_stim.csv and amplitude_ctrl_stim_dlight_up.csv), which are computed '
        f'session by session, so dropping the row is the same as rerunning without it. '
        f'{", ".join(no_amplitude)} has no ctrl-Up ACR and therefore no amplitude.',
        '',
    ]
    for label, panel in panels:
        test = wilcoxon(panel.ctrl, panel.stim)
        lines.append(f'{label}: ctrl median={panel.ctrl.median():.6g}, stim median='
                     f'{panel.stim.median():.6g}; two-sided Wilcoxon W={test.statistic:.9g}, '
                     f'p={test.pvalue:.12g}; n={len(panel)} sessions, '
                     f'n={panel.animal.nunique()} animals.')
    lines += ['', 'Figure: figures/dlight_hotspots/panel_lc_stim_v3.png.', '']
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    figure = FIGURE_ROOT / 'panel_lc_stim_v3.png'
    if figure.exists():
        raise FileExistsError(figure)
    panels = load_panels()
    make_figure(panels, figure)
    append_log(panels)


if __name__ == '__main__':
    main()
