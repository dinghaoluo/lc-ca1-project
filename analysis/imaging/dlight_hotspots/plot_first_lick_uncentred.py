# -*- coding: utf-8 -*-
'''Created on Fri Dec 04 18:00:00 2026

plot the uncentred first-lick Up fraction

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
import project_paths as pp
import rec_list
from plot_first_lick_up_fraction import recording_quintiles
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT / 'first_lick_all_trials'

#%% figure
def main():
    rows = []
    for recname in rec_list.recDLightDbh:
        rows.extend(recording_quintiles(recname))
    table = pd.DataFrame(rows)
    recording_mean = table.groupby('rec_id')['mean_fraction_centered'].transform('mean')
    table['mean_fraction_uncentred'] = table['mean_fraction_centered'] + recording_mean
    groups = [table.loc[table.quintile.eq(quintile)] for quintile in range(1, 6)]
    x_values = np.asarray([group.median_first_lick_s.median() for group in groups])
    y_values = np.asarray([group.mean_fraction_uncentred.mean() for group in groups])
    errors = np.asarray([group.mean_fraction_uncentred.sem() for group in groups])
    figure, axis = plt.subplots(figsize=(5, 4))
    axis.errorbar(x_values, y_values, yerr=errors, color='#228b22', marker='o', linewidth=1.5, capsize=3)
    axis.set_xlabel('First lick time (s)')
    axis.set_ylabel('Up-ACR response fraction')
    axis.spines[['top', 'right']].set_visible(False)
    figure.tight_layout()
    FIGURE_ROOT.mkdir(parents=True, exist_ok=True)
    figure.savefig(FIGURE_ROOT / 'first_lick_up_fraction_uncentred.png', dpi=200, facecolor='white')
    plt.close(figure)

if __name__ == '__main__':
    main()
