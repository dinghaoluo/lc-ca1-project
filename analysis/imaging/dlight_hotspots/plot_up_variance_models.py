'''
Created on Thu Nov 26 2026

plot observed and modelled Up variance ratios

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
from threadpoolctl import threadpool_limits


OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
CATEGORIES = (
    ('observed', 'ratio_up_median'),
    ('constant', None),
    ('p=0.5', 'sparse_0p5_up_median'),
    ('p=0.25', 'sparse_0p25_up_median'),
    ('p=0.1', 'sparse_0p1_up_median'),
)


#%% plot
def main():
    table = pd.read_csv(OUTPUT_ROOT / 'up_variance_split.csv')
    path = FIGURE_ROOT / 'up_variance_models.png'
    if path.exists():
        raise FileExistsError(path)
    values = np.column_stack([
        table['ratio_up_median'].to_numpy(),
        np.ones(len(table)),
        table['sparse_0p5_up_median'].to_numpy(),
        table['sparse_0p25_up_median'].to_numpy(),
        table['sparse_0p1_up_median'].to_numpy(),
    ])
    x = np.arange(len(CATEGORIES))
    fig, ax = plt.subplots(figsize=(6.2, 4.2))
    for row in values:
        ax.plot(x, row, color='0.65', linewidth=0.7, alpha=0.55,
                marker='o', markersize=3)
    medians = np.median(values, axis=0)
    ax.plot(x, medians, color='#228b22', linewidth=2, marker='o',
            markersize=5, label='Across-recording median')
    ax.plot([], [], color='0.65', linewidth=0.9, marker='o', markersize=3,
            label='Recording')
    ax.set_xticks(x, [label for label, _ in CATEGORIES])
    ax.set_ylabel('Response / baseline SD')
    ax.legend(frameon=False)
    ax.spines[['top', 'right']].set_visible(False)
    fig.tight_layout()
    FIGURE_ROOT.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=200, facecolor='white')
    plt.close(fig)

    lines = [
        '',
        '## 26 November 2026: observed and modelled Up variance ratios',
        '',
        f'I plotted the recording-level observed and modelled Up ratios for '
        f'{len(table)} recordings in {table.animal.nunique()} animals. The '
        f'across-recording medians are ' +
        ', '.join(f'{label}={value:.9g}'
                  for (label, _), value in zip(CATEGORIES, medians)) + '.',
        '',
        'Figure: figures/dlight_hotspots/up_variance_models.png.',
        '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))


if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
