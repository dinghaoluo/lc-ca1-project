# -*- coding: utf-8 -*-
'''Created on Fri Dec 04 18:00:00 2026

plot single-trial mean shifts for saved Up and Other ACRs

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
from scipy.stats import wilcoxon
from threadpoolctl import threadpool_limits
import project_paths as pp
from plot_up_other_distributions import (align_trials, event_frames,
    keep_aligned_trials, load_recording, recnames, trial_amplitudes)
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
EXAMPLES = ('AC964-20250130-06', 'AC967-20250220-02', 'AC969-20250319-02')

#%% helpers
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

def ecdf(axis, values, colour, label):
    values = np.sort(values[np.isfinite(values)])
    if len(values):
        fraction = np.arange(1, len(values) + 1) / len(values)
        axis.step(np.r_[values[0], values, values[-1]],
                  np.r_[0, fraction, 1], where='post', color=colour,
                  linewidth=1.3, label=label)

#%% analysis and figure
def main():
    rows = []
    examples = {}
    pooled = []
    for recname in recnames:
        behaviour, profile, traces = load_recording(recname)
        aligned, keep = keep_aligned_trials(
            align_trials(traces, event_frames(behaviour)))
        change, _, _ = trial_amplitudes(aligned)
        saved_up = profile['Up'].to_numpy(dtype=bool)
        groups = [change[group[:, None] & keep & np.isfinite(change)]
                  for group in (saved_up, ~saved_up)]
        rows.append((recname, np.median(groups[0]), np.median(groups[1]),
                     np.std(groups[0], ddof=1), np.std(groups[1], ddof=1)))
        pooled.extend(groups)
        if recname in EXAMPLES:
            examples[recname] = groups
    table = np.asarray([row[1:] for row in rows])
    low, high = np.percentile(np.concatenate(pooled), [1, 99])
    low = np.floor(low / 0.05) * 0.05
    high = np.ceil(high / 0.05) * 0.05
    figure, axes = plt.subplots(2, 3, figsize=(9.0, 6.5))
    for axis, recname in zip(axes[0], EXAMPLES):
        for values, colour, label in zip(examples[recname],
                                         ('#228b22', '0.5'), ('Up', 'Other')):
            ecdf(axis, values, colour, label)
        axis.set_title(recname)
        axis.set_xlim(low, high)
        axis.set_ylim(0, 1)
        axis.set_xlabel('dF/F change')
        axis.set_ylabel('Cumulative fraction')
        axis.spines[['top', 'right']].set_visible(False)
    axes[0, 0].legend(frameon=False)
    for axis, indices, ylabel in zip(axes[1, :2], ((0, 1), (2, 3)),
                                     ('Median dF/F change', 'SD of dF/F change')):
        up = table[:, indices[0]]
        other = table[:, indices[1]]
        axis.plot([0, 1], np.c_[up, other].T, color='0.75', linewidth=0.6)
        axis.plot([0, 1], [np.median(up), np.median(other)], 'ko-', linewidth=2)
        test = wilcoxon(up, other, alternative='two-sided')
        axis.text(0.5, 1.03, star_code(test.pvalue), transform=axis.transAxes,
                  ha='center')
        axis.set_xticks([0, 1], ['Up', 'Other'])
        axis.set_ylabel(ylabel)
        axis.spines[['top', 'right']].set_visible(False)
    axes[1, 2].set_visible(False)
    figure.tight_layout()
    path = FIGURE_ROOT / 'panel_mean_shift_v2.png'
    FIGURE_ROOT.mkdir(parents=True, exist_ok=True)
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)
    tests = (wilcoxon(table[:, 0], table[:, 1]),
             wilcoxon(table[:, 2], table[:, 3]))
    n_animals = len({row[0].split('-')[0] for row in rows})
    lines = ['', '## 4 December 2026: panel mean shift v2 correction', '',
             f'Using all valid trials and saved Up flags from {len(rows)} '
             f'recordings in {n_animals} animals.',
             f'Median: W={tests[0].statistic:.9g}, p={tests[0].pvalue:.12g}; '
             f'SD: W={tests[1].statistic:.9g}, p={tests[1].pvalue:.12g}; '
             f'n={len(rows)} recordings, n={n_animals} animals.', '',
             'Figure: figures/dlight_hotspots/panel_mean_shift_v2.png.', '']
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))

if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
