'''
Created on Tue Dec 8 2026

compare Up and Other single-trial SDs with Up called without the effect-size criterion

@author: Dinghao Luo
'''

#%% imports
import sys
from itertools import product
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
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from threadpoolctl import threadpool_limits

from plot_panel_mean_shift_v2 import star_code
from plot_up_other_distributions import (align_trials, classify_up, event_frames,
                                         keep_aligned_trials, load_recording, recnames,
                                         trial_amplitudes)

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
DEFINITIONS = (('saved', 'Saved Up flags'), ('shuffle', 'Shuffle-only Up'))
MEASURES    = (('pooled', 'SD of pooled dF/F change'),
               ('acr', 'Median ACR SD of dF/F change'))


#%% one recording
def recording_row(recname):
    behaviour, profile, traces = load_recording(recname)
    aligned, keep = keep_aligned_trials(align_trials(traces, event_frames(behaviour)))
    change, _, _ = trial_amplitudes(aligned)
    valid = keep & np.isfinite(change)

    # the saved profile keeps each ACR's trial-averaged amplitude and its 1000 shuffle means
    amplitude = profile['response_amplitude'].to_numpy(dtype=float)
    shuffle = np.stack(profile['shuff_response_amplitude'].to_numpy())
    edge = profile['edge'].to_numpy(dtype=bool)
    saved = profile['Up'].to_numpy(dtype=bool)
    recalled, _ = classify_up(amplitude, profile['effect_size'].to_numpy(dtype=float),
                              shuffle, edge)
    assert np.array_equal(recalled, saved)
    # an infinite effect size leaves only the edge and shuffle-percentile terms of classify_up
    shuffle_only, _ = classify_up(amplitude, np.full(len(amplitude), np.inf), shuffle, edge)

    acr_sd = np.nanstd(np.where(valid, change, np.nan), axis=1, ddof=1)
    row = dict(rec_id=recname, animal=recname.split('-')[0], n_acr=len(saved),
               n_trials=change.shape[1])
    for key, up in (('saved', saved), ('shuffle', shuffle_only)):
        row[f'n_up_{key}'] = int(up.sum())
        row[f'pct_up_{key}'] = float(100 * up.mean())
        for group, members in (('up', up), ('other', ~up)):
            row[f'pooled_sd_{key}_{group}'] = float(np.std(change[members[:, None] & valid],
                                                           ddof=1))
            row[f'acr_sd_{key}_{group}'] = float(np.nanmedian(acr_sd[members]))
    return row


#%% figure and report
def make_figure(table, path):
    figure, axes = plt.subplots(1, 4, figsize=(12.0, 3.4))
    # the two definitions of one measure share a scale
    axes[1].sharey(axes[0])
    axes[3].sharey(axes[2])
    for axis, ((measure, ylabel), (key, xlabel)) in zip(axes, product(MEASURES, DEFINITIONS)):
        up = table[f'{measure}_sd_{key}_up'].to_numpy()
        other = table[f'{measure}_sd_{key}_other'].to_numpy()
        axis.plot([0, 1], np.c_[up, other].T, color='0.75', linewidth=0.6)
        axis.plot([0, 1], [np.median(up), np.median(other)], 'ko-', linewidth=2)
        test = wilcoxon(up, other, alternative='two-sided')
        axis.text(0.5, 1.03, star_code(test.pvalue), transform=axis.transAxes, ha='center')
        axis.set_xticks([0, 1], ['Up', 'Other'])
        axis.set_xlabel(xlabel)
        axis.set_ylabel(ylabel)
        axis.spines[['top', 'right']].set_visible(False)
    figure.tight_layout()
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)


def append_log(table):
    n_animals = table.animal.nunique()
    changed = table.loc[table.n_up_shuffle != table.n_up_saved]
    added = (table.n_up_shuffle - table.n_up_saved).sum()
    if len(changed):
        change_text = (f'Dropping the effect-size term added {added} Up ACRs in total and changed '
                       f'the call in {len(changed)} of {len(table)} recordings: '
                       + '; '.join(f'{row.rec_id} {row.pct_up_saved:.3g}% to '
                                   f'{row.pct_up_shuffle:.3g}%' for row in changed.itertuples())
                       + '. Per-recording percentages are in the table.')
    else:
        change_text = ('Dropping the effect-size term changed no Up call in any recording, so the '
                       'shuffle-only percentages equal the saved ones recording by recording and '
                       'the two definitions give the same SD comparisons.')
    lines = [
        '', '## 8 December 2026: Up ACRs without the effect-size criterion', '',
        f'The saved profiles keep each ACR\'s trial-averaged response amplitude and its 1000 '
        f'circular-shift means, and classify_up on those columns reproduces every saved Up flag '
        f'in the {len(table)} recordings ({n_animals} animals). The shuffle-only call is the same '
        f'call with an infinite effect size passed in, so it differs from the saved flags by the '
        f'effect-size term alone and no shuffle was re-run. The SDs use all valid trials with '
        f'Jingyu\'s NaN rule, as in plot_panel_mean_shift_v2.py: (a) the SD of the pooled ACR x '
        f'trial dF/F changes of each group, (b) the median across the group\'s ACRs of each ACR\'s '
        f'SD across its kept trials. The two definitions of a measure share a y axis in the '
        f'figure.', '',
        f'Up percentage, mean across recordings: saved {table.pct_up_saved.mean():.4g}%, '
        f'shuffle-only {table.pct_up_shuffle.mean():.4g}% (medians {table.pct_up_saved.median():.4g}% '
        f'and {table.pct_up_shuffle.median():.4g}%). ' + change_text, '',
    ]
    for (measure, label), (key, definition) in product(MEASURES, DEFINITIONS):
        up = table[f'{measure}_sd_{key}_up']
        other = table[f'{measure}_sd_{key}_other']
        test = wilcoxon(up, other, alternative='two-sided')
        lines.append(
            f'{definition}, {label}: Up median={up.median():.6g}, Other median='
            f'{other.median():.6g}, median paired difference={np.median(up - other):.6g}, Up '
            f'below Other in {(up < other).sum()}; two-sided Wilcoxon W={test.statistic:.9g}, '
            f'p={test.pvalue:.12g}; n={len(table)} recordings, n={n_animals} animals.'
        )
    lines += ['', 'Figure: figures/dlight_hotspots/up_sd_shuffle_only.png.',
              'Per-recording results: outputs/da_hotspots/up_sd_shuffle_only.csv.', '']
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'up_sd_shuffle_only.csv'
    figure = FIGURE_ROOT / 'up_sd_shuffle_only.png'
    for path in (output, figure):
        if path.exists():
            raise FileExistsError(path)
    rows = []
    for recname in recnames:
        rows.append(recording_row(recname))
        print(f'{recname}: Up {rows[-1]["n_up_saved"]} saved, {rows[-1]["n_up_shuffle"]} '
              f'shuffle-only of {rows[-1]["n_acr"]}', flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(output, index=False)
    make_figure(table, figure)
    append_log(table)


if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
