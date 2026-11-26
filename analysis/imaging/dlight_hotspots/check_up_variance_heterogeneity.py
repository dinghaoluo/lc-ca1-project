'''
Created on Thu Nov 26 2026

characterise Up and Other variance-ratio heterogeneity

@author: Dinghao Luo
'''

#%% imports
import sys
from collections import defaultdict
from pathlib import Path

repo_root = Path(__file__).resolve().parents[3]
if str(repo_root) not in sys.path:
    sys.path.insert(0, str(repo_root))
if str(repo_root / 'utils') not in sys.path:
    sys.path.insert(0, str(repo_root / 'utils'))

import project_paths as pp
import rec_list

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from threadpoolctl import threadpool_limits

from analyse_acr_consistency_aligned import load_recording, event_frames
from grid_response_test import align_trials, keep_aligned_trials
from check_up_variance_split import (
    SPARSE_PROBABILITIES, direction_summary,
)


OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
N_SHUFFLE = 1000
SEED = 42


#%% summaries
def median_iqr_percentiles(values):
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if not len(values):
        return (np.nan,) * 5 + (0,)
    return (
        float(np.median(values)),
        float(np.percentile(values, 25)),
        float(np.percentile(values, 75)),
        float(np.percentile(values, 90)),
        float(np.percentile(values, 95)),
        int(len(values)),
    )


def directional_ratios(recname):
    behaviour, profile, traces = load_recording(recname)
    frames = event_frames(behaviour)
    aligned, keep = keep_aligned_trials(align_trials(traces, frames))
    response_change = (
        np.nanmean(aligned[:, :, 60:90], axis=2)
        - np.nanmean(aligned[:, :, 30:60], axis=2)
    )
    baseline_change = (
        np.nanmean(aligned[:, :, 30:60], axis=2)
        - np.nanmean(aligned[:, :, 0:30], axis=2)
    )
    kept_trials = np.flatnonzero(np.any(keep, axis=0))
    halves = np.array_split(
        np.random.RandomState(SEED).permutation(kept_trials), 2)
    groups = {'up': defaultdict(list), 'other': defaultdict(list)}
    models = {
        probability: defaultdict(list)
        for probability in SPARSE_PROBABILITIES
    }
    for train_trials, held_trials in (halves, halves[::-1]):
        up, ratios, sparse = direction_summary(
            response_change, baseline_change, keep, frames, traces,
            train_trials, held_trials, profile)
        for acr, ratio in enumerate(ratios):
            if np.isfinite(ratio):
                label = 'up' if up[acr] else 'other'
                groups[label][acr].append(ratio)
        for probability in SPARSE_PROBABILITIES:
            for acr, ratio in enumerate(sparse[probability]):
                if up[acr] and np.isfinite(ratio):
                    models[probability][acr].append(ratio)
    grouped = {
        label: np.asarray([np.mean(values) for values in ratios.values()])
        for label, ratios in groups.items()
    }
    model_values = {
        probability: np.asarray([np.mean(values) for values in ratios.values()])
        for probability, ratios in models.items()
    }
    return grouped, model_values, len(frames), len(kept_trials), len(profile)


def recording_summary(recname):
    grouped, models, n_trials, n_kept, n_acr = directional_ratios(recname)
    other = grouped['other']
    other_threshold = np.percentile(other[np.isfinite(other)], 95)
    up = grouped['up']
    row = dict(
        rec_id=recname,
        animal=recname.split('-')[0],
        n_trials=n_trials,
        n_kept_trials=n_kept,
        n_valid_acr=n_acr,
    )
    for label, values in (('up', up), ('other', other)):
        median, q25, q75, p90, p95, n = median_iqr_percentiles(values)
        row.update(
            **{
                f'ratio_{label}_median': median,
                f'ratio_{label}_q25': q25,
                f'ratio_{label}_q75': q75,
                f'ratio_{label}_p90': p90,
                f'ratio_{label}_p95': p95,
                f'ratio_{label}_n': n,
            }
        )
    finite_up = up[np.isfinite(up)]
    row['other_ratio_p95_threshold'] = other_threshold
    row['up_above_other_p95_fraction'] = float(
        np.mean(finite_up > other_threshold))
    row['up_above_other_p95_n'] = int(len(finite_up))
    for probability, values in models.items():
        label = str(probability).replace('.', 'p')
        finite = values[np.isfinite(values)]
        row[f'sparse_{label}_above_other_p95_fraction'] = float(
            np.mean(finite > other_threshold))
        row[f'sparse_{label}_above_other_p95_n'] = int(len(finite))
    return row, grouped, models


#%% report
def append_log(table, pooled_up, pooled_other):
    lines = [
        '',
        '## 26 November 2026: Up variance-ratio heterogeneity',
        '',
        f'I regenerated the per-ACR held-out response/baseline SD ratios from '
        f'{len(table)} recordings in {table.animal.nunique()} animals using the '
        f'split-half procedure, seed 42, Jingyu\'s full-window NaN rule and the '
        f'sparse-response construction from check_up_variance_split.py.',
        '',
    ]
    for label, values in (('Up', pooled_up), ('Other', pooled_other)):
        median, q25, q75, p90, p95, n = median_iqr_percentiles(values)
        lines.append(
            f'{label} ratio pooled over ACRs: median={median:.9g}, IQR '
            f'[{q25:.9g}, {q75:.9g}], 90th={p90:.9g}, 95th={p95:.9g}; '
            f'n={n} ACRs, n={table.rec_id.nunique()} recordings, '
            f'n={table.animal.nunique()} animals.'
        )
    fraction_columns = [
        ('up_above_other_p95_fraction', 'observed'),
        ('sparse_0p5_above_other_p95_fraction', 'p=0.5'),
        ('sparse_0p25_above_other_p95_fraction', 'p=0.25'),
        ('sparse_0p1_above_other_p95_fraction', 'p=0.1'),
    ]
    for column, label in fraction_columns:
        values = table[column].to_numpy()
        difference = values - 0.05
        test = wilcoxon(difference, alternative='two-sided')
        low, median, high = np.percentile(values, [25, 50, 75])
        lines.append(
            f'{label} Up ACRs above the same-recording Other 95th percentile: '
            f'median fraction={median:.9g}, IQR [{low:.9g}, {high:.9g}]; '
            f'two-sided Wilcoxon against 5% W={test.statistic:.9g}, '
            f'p={test.pvalue:.12g}; n={len(values)} recordings, '
            f'n={table.animal.nunique()} animals.'
        )
    lines += ['', 'Per-recording results: outputs/da_hotspots/up_variance_heterogeneity.csv.', '']
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))


#%% run
def main():
    output = OUTPUT_ROOT / 'up_variance_heterogeneity.csv'
    if output.exists():
        raise FileExistsError(output)
    rows = []
    pooled = {'up': [], 'other': []}
    for recname in rec_list.recDLightDbh:
        row, grouped, _ = recording_summary(recname)
        rows.append(row)
        pooled['up'].extend(grouped['up'][np.isfinite(grouped['up'])].tolist())
        pooled['other'].extend(grouped['other'][np.isfinite(grouped['other'])].tolist())
        print(f'{recname}: Up fraction={row["up_above_other_p95_fraction"]:.6g}', flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(output, index=False)
    append_log(table, pooled['up'], pooled['other'])


if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
