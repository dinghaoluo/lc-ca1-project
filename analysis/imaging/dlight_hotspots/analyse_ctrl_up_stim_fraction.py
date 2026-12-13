'''
Created on Sun Dec 13 2026

compare the fraction of ctrl-Up and of ctrl-Other ACRs that are Up in stimulation, with all ctrl trials
and all stimulation events, and map the Up ACRs of one session per animal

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
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from scipy.stats import wilcoxon
from threadpoolctl import threadpool_limits

import compare_ctrl_stim_dlight as comparison
from analyse_ctrl_stim_overlap_chance import session_calls
from analyse_stim_sessions_valid_acrs import spread

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
# image codes of the grid maps: no valid ACR, neither, ctrl-only Up, stim-only Up, common Up
COLOURS     = ('white', '0.85', '#2b7bba', '#f28e2b', '#5a2a82')
LABELS      = ('valid, Up in neither', 'ctrl only', 'stim only', 'common')


#%% per session
def session_fractions(acrs):
    ctrl_up, stim_up = acrs.ctrl_up.to_numpy(bool), acrs.stim_up.to_numpy(bool)
    n_up, n_other = ctrl_up.sum(), (~ctrl_up).sum()
    return dict(rec_id=acrs.rec_id.iloc[0], animal=acrs.animal.iloc[0], n_acr=len(acrs),
                n_ctrl_up=int(n_up), n_ctrl_other=int(n_other), n_stim_up=int(stim_up.sum()),
                n_common=int((ctrl_up & stim_up).sum()),
                up_in_stim=(ctrl_up & stim_up).sum() / n_up if n_up else np.nan,
                other_in_stim=(~ctrl_up & stim_up).sum() / n_other if n_other else np.nan)


def representative(table):
    # one session per animal: the fraction of ctrl-Up ACRs Up in stim closest to that animal's median,
    # the session with more ctrl-Up ACRs where two are equally close; fixed before any map was drawn
    chosen = []
    for _, group in table.dropna(subset=['up_in_stim']).groupby('animal'):
        distance = (group.up_in_stim - group.up_in_stim.median()).abs().round(12)
        chosen.append(group.assign(distance=distance)
                      .sort_values(['distance', 'n_ctrl_up', 'rec_id'], ascending=[True, False, True])
                      .rec_id.iloc[0])
    return chosen


def make_figure(acrs, table, chosen, path):
    figure, axes = plt.subplots(1, len(chosen), figsize=(3.1 * len(chosen), 3.6), squeeze=False)
    for axis, rec_id in zip(axes[0], chosen):
        session = acrs.loc[acrs.rec_id.eq(rec_id)]
        image = np.zeros((comparison.GRID_N, comparison.GRID_N), dtype=int)
        code = 1 + session.ctrl_up.astype(int) + 2 * session.stim_up.astype(int)
        image[session.grid_y, session.grid_x] = code
        axis.imshow(image, cmap=ListedColormap(COLOURS), vmin=0, vmax=len(COLOURS) - 1,
                    interpolation='nearest')
        row = table.set_index('rec_id').loc[rec_id]
        axis.set_title(f'{rec_id}\n{row.n_common} of {row.n_ctrl_up} ctrl-Up common, '
                       f'{row.n_stim_up} stim Up', fontsize=8)
        axis.set_xticks([])
        axis.set_yticks([])
    figure.legend(handles=[Patch(color=colour, label=label) for colour, label in zip(COLOURS[1:], LABELS)],
                  loc='lower center', ncol=len(LABELS), frameon=False, fontsize=8)
    figure.tight_layout(rect=(0, 0.07, 1, 1))
    # the two-line titles sit above the square maps, outside the layout of the empty margins
    figure.savefig(path, dpi=200, facecolor='white', bbox_inches='tight')
    plt.close(figure)


#%% report
def count_text(values):
    return f'{values.mean():.3g} (SD {values.std(ddof=1):.3g}, range {values.min()} to {values.max()})'


def append_log(table, chosen):
    paired = table.dropna(subset=['up_in_stim', 'other_in_stim'])
    test = wilcoxon(paired.up_in_stim, paired.other_in_stim)
    lines = [
        '', '## 13 December 2026: stimulation Up among ctrl-Up and ctrl-Other ACRs', '',
        f'All unique ctrl trials and all stimulation events, one Up call per condition and ACR (the calls '
        f'of analyse_ctrl_stim_overlap_chance.py; {len(table)} kept sessions, {table.animal.nunique()} '
        f'animals, valid ACRs). Per session, the fraction of ctrl-Up ACRs that are Up in stim and the '
        f'fraction of ctrl-Other ACRs that are Up in stim.', '',
        f'Fraction Up in stim, median [IQR] across sessions: ctrl-Up {spread(paired.up_in_stim)}, '
        f'ctrl-Other {spread(paired.other_in_stim)}, ctrl-Up higher in '
        f'{(paired.up_in_stim > paired.other_in_stim).sum()} of {len(paired)} (equal in '
        f'{(paired.up_in_stim == paired.other_in_stim).sum()}), paired Wilcoxon W={test.statistic:.6g}, '
        f'p={test.pvalue:.3g}; {len(table) - len(paired)} sessions have no ctrl-Up ACR. Mean fraction: '
        f'ctrl-Up {paired.up_in_stim.mean():.3g}, ctrl-Other {paired.other_in_stim.mean():.3g}.', '',
        f'Mean number per session over the {len(table)} sessions: ctrl-Up ACRs '
        f'{count_text(table.n_ctrl_up)}; common Up ACRs (ctrl and stim) {count_text(table.n_common)}. '
        f'Totals: {table.n_common.sum()} common of {table.n_ctrl_up.sum()} ctrl-Up ACRs, and '
        f'{(table.n_stim_up - table.n_common).sum()} stim-Up of {table.n_ctrl_other.sum()} ctrl-Other.', '',
        f'Figure: figures/dlight_hotspots/ctrl_stim_up_grid.png, one session per animal, the one whose '
        f'ctrl-Up fraction is closest to the animal median (chosen before drawing): {", ".join(chosen)}. '
        f'Per session: outputs/da_hotspots/ctrl_up_stim_fraction.csv; per ACR: '
        f'ctrl_up_stim_calls_per_acr.csv.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'ctrl_up_stim_fraction.csv'
    acr_output = OUTPUT_ROOT / 'ctrl_up_stim_calls_per_acr.csv'
    figure = FIGURE_ROOT / 'ctrl_stim_up_grid.png'
    for path in (output, acr_output, figure):
        if path.exists():
            raise FileExistsError(path)
    counts = pd.read_csv(OUTPUT_ROOT / 'up_reliability_full_depth_counts.csv')
    saved = counts.loc[counts.pair.eq('ctrl_stim')].set_index('rec_id')
    sessions = comparison.final_sessions()
    sessions = sessions.loc[sessions.session.isin(saved.index)]
    assert len(sessions) == len(saved)
    with ProcessPoolExecutor(max_workers=6, initializer=threadpool_limits, initargs=(1,)) as pool:
        acrs = pd.concat(pool.map(session_calls, [row for _, row in sessions.iterrows()]), ignore_index=True)
    table = pd.DataFrame([session_fractions(group) for _, group in acrs.groupby('rec_id', sort=False)])
    check = saved.loc[table.rec_id]
    assert np.array_equal(table.n_ctrl_up, check.n_up_a) and np.array_equal(table.n_stim_up, check.n_up_b)
    assert np.array_equal(table.n_common, check.both)
    chosen = representative(table)
    acrs.to_csv(acr_output, index=False)
    table.to_csv(output, index=False)
    make_figure(acrs, table, chosen, figure)
    append_log(table, chosen)


if __name__ == '__main__':
    main()
