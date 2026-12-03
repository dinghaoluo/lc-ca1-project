'''
Created on Tue Dec 2 2026

plot panel mean shifts in single-trial dF/F responses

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

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from threadpoolctl import threadpool_limits
import project_paths as pp
from plot_up_other_distributions import load_recording, event_frames, recnames, align_trials, keep_aligned_trials, trial_amplitudes

FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT

def ecdf(ax, values, colour, label):
    values = np.sort(values[np.isfinite(values)])
    if len(values):
        ax.step(np.r_[values[0], values], np.r_[0, np.arange(1, len(values) + 1) / len(values)],
                where='post', color=colour, label=label, linewidth=1.3)

def main():
    path = FIGURE_ROOT / 'panel_mean_shift.png'
    if path.exists():
        raise FileExistsError(path)
    medians = []
    example = None
    for recname in recnames:
        behaviour, profile, traces = load_recording(recname)
        frames = event_frames(behaviour)
        aligned, keep = keep_aligned_trials(align_trials(traces, frames))
        change, _, _ = trial_amplitudes(aligned)
        saved = profile['Up'].to_numpy(dtype=bool)
        up = change[saved[:, None] & keep & np.isfinite(change)]
        other = change[(~saved)[:, None] & keep & np.isfinite(change)]
        medians.append((recname, np.nanmedian(up), np.nanmedian(other)))
        if recname == 'AC964-20250130-06':
            example = (up, other)
    if example is None:
        raise ValueError('example recording not found')
    table = pd.DataFrame(medians, columns=['rec_id', 'up', 'other'])
    fig, axes = plt.subplots(1, 2, figsize=(8.0, 3.5))
    ecdf(axes[0], example[0], '#228b22', 'Up ACRs')
    ecdf(axes[0], example[1], '0.5', 'Other ACRs')
    axes[0].set_xlabel('dF/F change')
    axes[0].set_ylabel('Cumulative fraction of ACR-trials')
    axes[0].legend(frameon=False)
    for _, row in table.iterrows():
        axes[1].plot([0, 1], [row.up, row.other], color='0.75', linewidth=0.7)
    axes[1].plot([0, 1], [table.up.median(), table.other.median()], color='k', marker='o', linewidth=2, label='Median')
    axes[1].set_xticks([0, 1], ['Up ACRs', 'Other ACRs'])
    axes[1].set_ylabel('Median dF/F change')
    axes[1].legend(frameon=False)
    for axis in axes:
        axis.spines[['top', 'right']].set_visible(False)
    fig.tight_layout()
    FIGURE_ROOT.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=200, facecolor='white')
    plt.close(fig)
    lines = ['', '## 2 December 2026: panel mean shift', '',
             f'Using the single-trial dF/F changes from {len(table)} recordings in {table.rec_id.str.split("-").str[0].nunique()} animals, the pooled recording medians were Up={table.up.median():.6g} and Other={table.other.median():.6g}; paired median difference={np.median(table.up-table.other):.6g}.', '', 'Figure: figures/dlight_hotspots/panel_mean_shift.png.', '']
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()



