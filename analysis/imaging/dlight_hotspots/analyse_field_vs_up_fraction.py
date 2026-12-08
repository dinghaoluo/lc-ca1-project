# -*- coding: utf-8 -*-
'''Created on Fri Dec 04 18:00:00 2026

analyse stimulation whole-field response against dLight Up fraction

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
from scipy.stats import spearmanr
import project_paths as pp
from compare_ctrl_stim_dlight import EXCLUDED_SESSIONS
import sys as _sys
_sys.modules['numpy._core'] = np.core
_sys.modules['numpy._core.multiarray'] = np.core.multiarray
OUT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIG = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT

#%% event response
def session_response(recname, max_duration_s):
    root = pp.HPC_DLIGHT_LC_OPTO_STEM / 'all_sessions' / recname / 'processed_data'
    wholefield_path = root / f'{recname}_wholefield_dFF_stim.npy'
    wholefield = np.load(wholefield_path)
    payload_path = root / f'{recname}_opto_plot_payload.npy'
    payload = np.load(payload_path, allow_pickle=True).item()
    time = np.asarray(payload['taxis'])
    traces = np.asarray(payload['trace_dFF_aligned'])
    response_start = np.searchsorted(time, max_duration_s, side='left')
    baseline = (time >= -1) & (time < 0)
    response = (time >= max_duration_s) & (time < max_duration_s + 1)
    values = np.nanmean(traces[:, response], axis=1) - np.nanmean(traces[:, baseline], axis=1)
    return float(np.nanmedian(values)), wholefield.shape, (float(time[0]), float(time[-1]), len(time))

#%% figure and report
def main():
    table = pd.read_csv(OUT / 'up_fraction_ctrl_stim.csv')
    table = table.loc[~table.rec_id.isin(EXCLUDED_SESSIONS)].copy()
    inventory = pd.read_csv(OUT / 'ctrl_stim_inventory.csv')
    inventory = inventory.set_index('session')
    responses = []
    shapes = []
    axes = []
    for recname in table.rec_id:
        value, shape, time_axis = session_response(recname, inventory.loc[recname, 'max_stim_duration_s'])
        responses.append(value)
        shapes.append(shape)
        axes.append(time_axis)
    table['field_response'] = responses
    test = spearmanr(table.field_response, table.dlight_stim_up_pct)
    figure, axis = plt.subplots(figsize=(5, 4))
    for animal, group in table.groupby('animal'):
        axis.scatter(group.field_response, group.dlight_stim_up_pct, label=animal)
    axis.set_xlabel('Whole-field dF/F response to stimulation')
    axis.set_ylabel('Stim % Up ACRs')
    axis.legend(frameon=False)
    axis.spines[['top', 'right']].set_visible(False)
    figure.tight_layout()
    FIG.mkdir(parents=True, exist_ok=True)
    figure.savefig(FIG / 'field_vs_up_fraction.png', dpi=200, facecolor='white')
    plt.close(figure)
    lines = ['', '## 4 December 2026: whole-field response correction', '', 'The whole-field file and event payload were read for each session. The saved whole-field array is a mean aligned trace with shape 360, and the payload supplies the stimulation-event traces. I computed each event response as mean dF/F over [0, 1) s after stimulation offset minus mean over [-1, 0) s before onset, then took the session median.', f'Spearman rho={test.statistic:.9g}, p={test.pvalue:.12g}; n={len(table)} sessions, n={table.animal.nunique()} animals.', f'Whole-field shapes={sorted(set(shapes))}; time axes={sorted(set(axes))}.', '', 'Figure: figures/dlight_hotspots/field_vs_up_fraction.png.', '']
    with (OUT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))

if __name__ == '__main__':
    main()
