'''
Created on Thu Nov 26 2026

analyse first-lick time against continuous Up-ACR responses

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
from common_functions import mpl_formatting
mpl_formatting()
import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr, wilcoxon
from threadpoolctl import threadpool_limits

from compare_early_late_aligned import (
    load_recording, speed_vectors, valid_trials,
)
from grid_response_test import quantify_grid_response


OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
N_SHUFFLE = 1000
SEED = 42


#%% correlations
def safe_spearman(left, right):
    finite = np.isfinite(left) & np.isfinite(right)
    if finite.sum() < 3 or np.ptp(left[finite]) == 0 or np.ptp(right[finite]) == 0:
        return np.nan, int(finite.sum())
    return float(spearmanr(left[finite], right[finite]).statistic), int(finite.sum())


def partial_spearman(left, right, control):
    finite = np.isfinite(left) & np.isfinite(right) & np.isfinite(control)
    if finite.sum() < 4:
        return np.nan, int(finite.sum())
    x = rankdata(left[finite])
    y = rankdata(right[finite])
    z = rankdata(control[finite])
    design = np.column_stack((np.ones(len(z)), z))
    x_residual = x - design @ np.linalg.lstsq(design, x, rcond=None)[0]
    y_residual = y - design @ np.linalg.lstsq(design, y, rcond=None)[0]
    if np.ptp(x_residual) == 0 or np.ptp(y_residual) == 0:
        return np.nan, int(finite.sum())
    return float(np.corrcoef(x_residual, y_residual)[0, 1]), int(finite.sum())


def fisher_z(value):
    return float(np.arctanh(value)) if np.isfinite(value) and abs(value) < 1 else np.nan


def median_iqr(values):
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    return tuple(np.percentile(values, [25, 50, 75])) if len(values) else (np.nan, np.nan, np.nan)


#%% one recording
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
    result = quantify_grid_response(
        traces, frames, n_shuffle=N_SHUFFLE,
        seed=SEED, return_single_trial=True,
    )
    speed = speed_vectors(behaviour, n)
    speed_values = np.asarray([
        np.nanmean(speed[trial]) if trial in speed else np.nan
        for trial in selected
    ])
    n_speed_missing = int((~np.isfinite(speed_values)).sum())
    first_lick_s = first_lick[selected] / 1000
    up = profile['Up'].to_numpy(dtype=bool)
    change = result['trial_amplitude']
    keep = result['keep']
    threshold = np.nanpercentile(
        result['shuffle_single_trial_amplitude'].reshape(len(profile), -1),
        95,
        axis=1,
    )
    effect = np.divide(
        change, result['pooled_std'][:, None],
        out=np.full(change.shape, np.nan),
        where=np.isfinite(result['pooled_std'][:, None])
        & (result['pooled_std'][:, None] != 0),
    )
    responding = (
        (change > threshold[:, None])
        & (effect > 0.05)
        & keep
    )
    n_up = keep[up].sum(axis=0)
    up_mean = np.divide(
        np.nansum(change[up], axis=0),
        n_up,
        out=np.full(len(frames), np.nan),
        where=n_up > 0,
    )
    up_count = responding[up].sum(axis=0)
    usable = (
        np.isfinite(first_lick_s)
        & np.isfinite(speed_values)
        & np.isfinite(up_mean)
    )
    first_lick_s = first_lick_s[usable]
    speed_values = speed_values[usable]
    up_mean = up_mean[usable]
    up_count = up_count[usable]
    rho_mean, n_mean = safe_spearman(first_lick_s, up_mean)
    rho_count, n_count = safe_spearman(first_lick_s, up_count)
    partial_mean, n_partial_mean = partial_spearman(
        first_lick_s, up_mean, speed_values)
    partial_count, n_partial_count = partial_spearman(
        first_lick_s, up_count, speed_values)
    row = dict(
        rec_id=recname,
        animal=recname.split('-')[0],
        n_first_lick_trials=len(selected),
        n_usable_trials=len(first_lick_s),
        n_speed_missing=n_speed_missing,
        n_up_acr=int(up.sum()),
        rho_first_lick_mean=rho_mean,
        rho_first_lick_count=rho_count,
        rho_partial_mean=partial_mean,
        rho_partial_count=partial_count,
        n_first_lick_mean=n_mean,
        n_first_lick_count=n_count,
        n_partial_mean=n_partial_mean,
        n_partial_count=n_partial_count,
        median_speed=np.nanmedian(speed_values) if len(speed_values) else np.nan,
    )
    row.update(
        z_first_lick_mean=fisher_z(rho_mean),
        z_first_lick_count=fisher_z(rho_count),
        z_partial_mean=fisher_z(partial_mean),
        z_partial_count=fisher_z(partial_count),
    )
    quintiles = []
    if len(up_mean) >= 5 and np.std(up_mean) > 0:
        response_z = (up_mean - np.mean(up_mean)) / np.std(up_mean)
        order = np.argsort(first_lick_s)
        for quintile, indices in enumerate(np.array_split(order, 5), 1):
            quintiles.append(dict(
                rec_id=recname,
                quintile=quintile,
                median_first_lick_s=float(np.median(first_lick_s[indices])),
                mean_response_z=float(np.mean(response_z[indices])),
            ))
    return row, quintiles


#%% report and figure
def append_log(table):
    lines = [
        '',
        '## 26 November 2026: continuous first-lick responses',
        '',
        f'I used Jingyu\'s first-lick definition, taking the first aligned lick '
        f'after 0.5 s, and excluded trials without a first lick. Mean running speed '
        f'is the 0 to 4 s mean from the existing speed vectors. Response thresholds '
        f'are the per-ACR 95th-percentile circular-shuffle thresholds with effect '
        f'size above 0.05.',
        '',
    ]
    for measure, label in (
        ('z_first_lick_mean', 'Up-ACR mean response'),
        ('z_first_lick_count', 'responding Up-ACR count'),
        ('z_partial_mean', 'partial Up-ACR mean response'),
        ('z_partial_count', 'partial responding Up-ACR count'),
    ):
        values = table[measure].dropna().to_numpy()
        low, median, high = median_iqr(values)
        test = wilcoxon(values, alternative='two-sided')
        lines.append(
            f'{label}: Fisher-z median={median:.9g}, IQR '
            f'[{low:.9g}, {high:.9g}]; two-sided Wilcoxon against 0 '
            f'W={test.statistic:.9g}, p={test.pvalue:.12g}; n={len(values)} '
            f'recordings, n={table.loc[table[measure].notna(), "animal"].nunique()} animals.'
        )
    lines += [
        '',
        f'Continuous first-lick figure uses {table.n_usable_trials.gt(0).sum()} '
        f'recordings from {table.animal.nunique()} animals.',
        'Figure: figures/dlight_hotspots/first_lick_continuous.png.',
        'Per-recording results: outputs/da_hotspots/first_lick_continuous.csv.',
        '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))


def make_figure(quintile_table):
    path = FIGURE_ROOT / 'first_lick_continuous.png'
    if path.exists():
        raise FileExistsError(path)
    groups = []
    for quintile in range(1, 6):
        subset = quintile_table.loc[quintile_table.quintile.eq(quintile)]
        groups.append(subset)
    x = np.asarray([group.median_first_lick_s.median() for group in groups])
    y = np.asarray([group.mean_response_z.mean() for group in groups])
    sem = np.asarray([
        group.mean_response_z.std(ddof=1) / np.sqrt(len(group))
        for group in groups
    ])
    fig, ax = plt.subplots(figsize=(5.0, 4.0))
    ax.errorbar(x, y, yerr=sem, color='#228b22', marker='o',
                linewidth=1.5, capsize=3)
    ax.set_xlabel('First lick time (s)')
    ax.set_ylabel('Up-ACR mean response (z-score)')
    ax.spines[['top', 'right']].set_visible(False)
    fig.tight_layout()
    FIGURE_ROOT.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=200, facecolor='white')
    plt.close(fig)


#%% run
def main():
    output = OUTPUT_ROOT / 'first_lick_continuous.csv'
    if output.exists():
        raise FileExistsError(output)
    rows, quintiles = [], []
    for recname in rec_list.recDLightDbh:
        row, values = recording_summary(recname)
        rows.append(row)
        quintiles.extend(values)
        print(f'{recname}: usable trials={row["n_usable_trials"]}, '
              f'rho mean={row["rho_first_lick_mean"]:.6g}', flush=True)
    table = pd.DataFrame(rows)
    quintile_table = pd.DataFrame(quintiles)
    table.to_csv(output, index=False)
    make_figure(quintile_table)
    append_log(table)


if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
