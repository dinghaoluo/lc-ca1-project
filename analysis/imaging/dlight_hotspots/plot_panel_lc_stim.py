'''
Created on Wed Dec 2 2026

plot paired ctrl and stim Up fractions and Up-ACR amplitudes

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
from common_functions import mpl_formatting
mpl_formatting()
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

from compare_ctrl_stim_dlight import EXCLUDED_SESSIONS

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT


#%% panels
def panel_tables():
    fraction = pd.read_csv(OUTPUT_ROOT / 'up_fraction_ctrl_stim.csv')
    amplitude = pd.read_csv(OUTPUT_ROOT / 'amplitude_ctrl_stim_split.csv')
    # the split-trial amplitudes keep the ctrl Up call and the ctrl estimate on separate trials
    amplitude = amplitude.loc[amplitude.group.eq('ctrl_up')]
    fraction = fraction.loc[~fraction.rec_id.isin(EXCLUDED_SESSIONS)]
    amplitude = amplitude.loc[~amplitude.rec_id.isin(EXCLUDED_SESSIONS)]
    panels = []
    for channel, label in (('dlight', 'dLight'), ('red', 'red')):
        table = fraction[['rec_id', 'animal', f'{channel}_ctrl_up_pct', f'{channel}_stim_up_pct']]
        table.columns = ['rec_id', 'animal', 'ctrl', 'stim']
        panels.append((f'% Up ACRs, {label}', f'Up ACRs, {label} (%)', table))
    for channel, label in (('dlight', 'dLight'), ('red', 'red')):
        table = amplitude.loc[amplitude.channel.eq(channel),
                              ['rec_id', 'animal', 'median_ctrl', 'median_stim']]
        table.columns = ['rec_id', 'animal', 'ctrl', 'stim']
        panels.append((f'Up-ACR amplitude, {label}', f'Up-ACR amplitude, {label} (dF/F)', table))
    return [(name, ylabel, table.dropna(subset=['ctrl', 'stim'])) for name, ylabel, table in panels]


def make_figure(panels, path):
    fig, axes = plt.subplots(2, 2, figsize=(5.6, 5.8))
    # the fractions share a scale; one extreme dLight amplitude would flatten the red panel
    axes[0, 1].sharey(axes[0, 0])
    for ax, (_, ylabel, table) in zip(axes.flat, panels):
        ax.plot([0, 1], table[['ctrl', 'stim']].to_numpy().T, color='0.75', linewidth=0.7)
        ax.plot([0, 1], table[['ctrl', 'stim']].median().to_numpy(), color='k', marker='o',
                linewidth=2, zorder=3)
        ax.set_xticks([0, 1], ['ctrl', 'stim'])
        ax.set_xlim(-0.25, 1.25)
        ax.set_ylabel(ylabel)
        ax.spines[['top', 'right']].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=200, facecolor='white')
    plt.close(fig)


#%% report
def append_log(panels):
    lines = [
        '', '## 2 December 2026: ctrl and stim panel', '',
        'The panel redraws the saved session values: Up fractions from '
        'up_fraction_ctrl_stim.csv and the ctrl-Up group of amplitude_ctrl_stim_split.csv, '
        'where ctrl Up is called on one half of the ctrl trials and the ctrl amplitude is '
        'estimated on the other. The two fraction panels share a y axis; the amplitude panels '
        'each have their own, since A136i-20250731-01 (two ctrl-Up ACRs, dLight amplitude '
        '-0.87 ctrl and -1.93 stim) would otherwise flatten the red panel. Every session is '
        'drawn. Black is the across-session median.', '',
    ]
    for name, _, table in panels:
        difference = table.stim.to_numpy() - table.ctrl.to_numpy()
        test = wilcoxon(difference, alternative='two-sided')
        lines.append(f'{name}: ctrl median={table.ctrl.median():.9g}, stim median='
                     f'{table.stim.median():.9g}, median paired difference='
                     f'{np.median(difference):.9g}; two-sided paired Wilcoxon '
                     f'W={test.statistic:.9g}, p={test.pvalue:.12g}; n={len(table)} sessions, '
                     f'n={table.animal.nunique()} animals.')
    lines += ['', 'Figure: figures/dlight_hotspots/panel_lc_stim.png.', '']
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    path = FIGURE_ROOT / 'panel_lc_stim.png'
    if path.exists():
        raise FileExistsError(path)
    panels = panel_tables()
    make_figure(panels, path)
    append_log(panels)


if __name__ == '__main__':
    main()
