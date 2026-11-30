'''
Created on Mon Nov 30 2026

analyse first-lick similarity of ACR response patterns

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
import rec_list

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon
from threadpoolctl import threadpool_limits

from compare_early_late_aligned import load_recording, speed_vectors, valid_trials
from grid_response_test import align_trials, keep_aligned_trials, trial_amplitudes


OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
DISTANCES = (1, 2, 3, 4)
GROUPS = (('up', 'Up ACRs'), ('all', 'all valid ACRs'))


#%% summaries
def pearson(left, right):
    finite = np.isfinite(left) & np.isfinite(right)
    if finite.sum() < 3 or np.ptp(left[finite]) == 0 or np.ptp(right[finite]) == 0:
        return np.nan
    return float(np.corrcoef(left[finite], right[finite])[0, 1])


def median_iqr(values):
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    return tuple(np.percentile(values, [25, 50, 75])) if len(values) else (np.nan, np.nan, np.nan)


#%% one recording
def group_summary(change, keep, group_mask, quintiles, group):
    pattern = []
    for indices in quintiles:
        values = change[group_mask][:, indices]
        available = keep[group_mask][:, indices]
        count = available.sum(axis=1)
        mean = np.divide(
            np.nansum(values, axis=1),
            count,
            out=np.full(values.shape[0], np.nan),
            where=count > 0,
        )
        pattern.append(mean)
    pattern = np.asarray(pattern)
    complete = np.all(np.isfinite(pattern), axis=0)
    pattern = pattern[:, complete]
    correlations = {}
    pairs = []
    for first in range(5):
        for second in range(first + 1, 5):
            distance = second - first
            value = pearson(pattern[first], pattern[second])
            pairs.append((distance, value))
            correlations.setdefault(distance, []).append(value)
    row = dict(
        group=group,
        n_pattern_acr=int(pattern.shape[1]),
        n_pairs=int(np.isfinite([value for _, value in pairs]).sum()),
    )
    for distance in DISTANCES:
        row[f'correlation_distance_{distance}'] = (
            float(np.nanmean(correlations[distance]))
            if np.any(np.isfinite(correlations[distance])) else np.nan
        )
    finite_pairs = [
        (distance, value) for distance, value in pairs if np.isfinite(value)
    ]
    if len(finite_pairs) >= 3:
        distances = np.asarray([distance for distance, _ in finite_pairs])
        values = np.asarray([value for _, value in finite_pairs])
        row['correlation_slope'] = float(np.polyfit(distances, values, 1)[0])
    else:
        row['correlation_slope'] = np.nan
    return row


def recording_summary(recname):
    behaviour, profile, traces = load_recording(recname)
    valid, _, _, first_lick = valid_trials(behaviour)
    run = np.asarray(behaviour['run_onset_frames'], dtype=float)
    n = min(len(valid), len(run), len(first_lick))
    selected = np.flatnonzero(
        valid[:n]
        & np.isfinite(first_lick[:n])
        & np.isfinite(run[:n])
        & (run[:n] != -1)
    )
    frames = run[selected].astype(int)
    aligned, keep = keep_aligned_trials(align_trials(traces, frames))
    change, _, _ = trial_amplitudes(aligned)
    speed = speed_vectors(behaviour, n)
    speed_values = np.asarray([
        np.nanmean(speed[trial]) if trial in speed else np.nan
        for trial in selected
    ])
    up = profile['Up'].to_numpy(dtype=bool)
    up_count = keep[up].sum(axis=0)
    up_mean = np.divide(
        np.nansum(change[up], axis=0),
        up_count,
        out=np.full(len(frames), np.nan),
        where=up_count > 0,
    )
    first_lick_s = first_lick[selected] / 1000
    usable = (
        np.isfinite(first_lick_s)
        & np.isfinite(speed_values)
        & np.isfinite(up_mean)
    )
    order = np.argsort(first_lick_s[usable])
    quintiles = np.array_split(order, 5)
    change = change[:, usable]
    keep = keep[:, usable]
    rows = []
    for group, _ in GROUPS:
        group_mask = up if group == 'up' else np.ones(len(up), dtype=bool)
        row = group_summary(change, keep, group_mask, quintiles, group)
        row.update(
            rec_id=recname,
            animal=recname.split('-')[0],
            n_first_lick_trials=len(selected),
            n_usable_trials=int(usable.sum()),
        )
        rows.append(row)
    return rows


#%% report
def append_log(table):
    lines = [
        '',
        '## 30 November 2026: first-lick ACR pattern similarity',
        '',
        f'I used the trials, first-lick definition and quintile binning from '
        f'analyse_first_lick_continuous.py, giving {table.rec_id.nunique()} recordings '
        f'from {table.animal.nunique()} animals. ACRs missing from any quintile were '
        f'excluded before pairwise Pearson correlations. The slope is the linear '
        f'fit of the ten pairwise correlations against quintile distance 1 to 4.',
        '',
    ]
    for group, label in GROUPS:
        subset = table.loc[table.group.eq(group)]
        for distance in DISTANCES:
            values = subset[f'correlation_distance_{distance}'].to_numpy()
            low, median, high = median_iqr(values)
            lines.append(
                f'{label}, distance {distance}: median correlation={median:.9g}, '
                f'IQR [{low:.9g}, {high:.9g}]; n={len(values)} recordings, '
                f'n={subset.animal.nunique()} animals.'
            )
        slopes = subset.correlation_slope.dropna().to_numpy()
        low, median, high = median_iqr(slopes)
        test = wilcoxon(slopes, alternative='two-sided')
        lines.append(
            f'{label}, correlation slope: median={median:.9g}, IQR '
            f'[{low:.9g}, {high:.9g}]; two-sided Wilcoxon against 0 '
            f'W={test.statistic:.9g}, p={test.pvalue:.12g}; n={len(slopes)} '
            f'recordings, n={subset.loc[subset.correlation_slope.notna(), "animal"].nunique()} animals.'
        )
    lines += ['', 'Figure: figures/dlight_hotspots/first_lick_pattern_similarity.png.',
              'Per-recording results: outputs/da_hotspots/first_lick_pattern_similarity.csv.', '']
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))


#%% figure and run
def make_figure(table):
    path = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT / 'first_lick_pattern_similarity.png'
    if path.exists():
        raise FileExistsError(path)
    fig, ax = plt.subplots(figsize=(5.0, 4.0))
    colours = {'up': '#228b22', 'all': '#4477aa'}
    labels = {'up': 'Up ACRs', 'all': 'all valid ACRs'}
    x = np.asarray(DISTANCES)
    for group in ('up', 'all'):
        subset = table.loc[table.group.eq(group)]
        means = np.asarray([
            subset[f'correlation_distance_{distance}'].mean()
            for distance in DISTANCES
        ])
        sem = np.asarray([
            subset[f'correlation_distance_{distance}'].std(ddof=1)
            / np.sqrt(subset[f'correlation_distance_{distance}'].notna().sum())
            for distance in DISTANCES
        ])
        ax.errorbar(x, means, yerr=sem, color=colours[group],
                    marker='o', linewidth=1.5, capsize=3, label=labels[group])
    ax.set_xlabel('Quintile distance')
    ax.set_ylabel('Pearson correlation of ACR patterns')
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(frameon=False)
    fig.tight_layout()
    pp.DLIGHT_HOTSPOTS_FIGURE_ROOT.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=200, facecolor='white')
    plt.close(fig)


def main():
    output = OUTPUT_ROOT / 'first_lick_pattern_similarity.csv'
    if output.exists():
        raise FileExistsError(output)
    rows = []
    for recname in rec_list.recDLightDbh:
        rows.extend(recording_summary(recname))
        print(f'{recname}: pattern correlations complete', flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(output, index=False)
    make_figure(table)
    append_log(table)


if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
