'''
Created on Wed Dec 2 2026

repeat the first-lick correlations with run-onset speed and single-trial A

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
from scipy.stats import wilcoxon
from threadpoolctl import threadpool_limits

from analyse_first_lick_continuous import (safe_spearman, partial_spearman, fisher_z,
                                           median_iqr)
from compare_early_late_aligned import load_recording, valid_trials
from grid_response_test import quantify_grid_response
from plot_up_other_distributions import template_amplitudes

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
N_SHUFFLE   = 1000
SEED        = 42
HALF_WINDOW = 1000  # samples of the 1 kHz speed trace on each side of run onset
MIN_UP      = 5
MEASURES    = (('mean', 'Up mean dF/F change'),
               ('a', 'Up mean single-trial A'),
               ('fraction', 'fraction of Up ACRs responding'))


#%% per-trial quantities
def onset_speed(behaviour, trials):
    time = np.asarray(behaviour['upsampled_timestamps_ms'], dtype=float)
    speed = np.asarray(behaviour['upsampled_speed_cm_s'], dtype=float)
    onsets = np.asarray(behaviour['run_onsets'], dtype=float)
    values = np.full(len(trials), np.nan)
    for i, trial in enumerate(trials):
        if not np.isfinite(onsets[trial]):
            continue
        centre = np.searchsorted(time, onsets[trial] - 0.5)
        if centre >= HALF_WINDOW and centre + HALF_WINDOW <= len(speed):
            values[i] = np.mean(speed[centre - HALF_WINDOW:centre + HALF_WINDOW])
    return values


def acr_mean(values, valid):
    count = valid.sum(axis=0)
    return np.divide(np.where(valid, values, 0).sum(axis=0), count,
                     out=np.full(values.shape[1], np.nan), where=count > 0)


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
    result = quantify_grid_response(traces, frames, n_shuffle=N_SHUFFLE,
                                    seed=SEED, return_single_trial=True)
    change, keep = result['trial_amplitude'], result['keep']
    threshold = np.nanpercentile(
        result['shuffle_single_trial_amplitude'].reshape(len(profile), -1), 95, axis=1)
    effect = np.divide(change, result['pooled_std'][:, None],
                       out=np.full(change.shape, np.nan),
                       where=np.isfinite(result['pooled_std'][:, None])
                       & (result['pooled_std'][:, None] != 0))
    responding = (change > threshold[:, None]) & (effect > 0.05) & keep
    coefficient, used_folds = template_amplitudes(recname, frames, profile, traces,
                                                  result['aligned'], keep)

    up = profile['Up'].to_numpy(dtype=bool)
    trial_values = {
        'mean': acr_mean(change[up], keep[up]),
        'a': acr_mean(coefficient[up], np.isfinite(coefficient[up])),
        'fraction': acr_mean(responding[up].astype(float), keep[up]),
    }
    first_lick_s = first_lick[selected] / 1000
    speed = onset_speed(behaviour, selected)
    usable = np.isfinite(first_lick_s) & np.isfinite(speed)

    row = dict(rec_id=recname, animal=recname.split('-')[0], n_up_acr=int(up.sum()),
               n_first_lick_trials=len(selected), n_speed_missing=int((~np.isfinite(speed)).sum()),
               n_folds_a=used_folds, median_onset_speed=float(np.nanmedian(speed)))
    for key, _ in MEASURES:
        values = trial_values[key][usable]
        rho, n_trials = safe_spearman(first_lick_s[usable], values)
        partial, n_partial = partial_spearman(first_lick_s[usable], values, speed[usable])
        row.update({f'rho_{key}': rho, f'z_{key}': fisher_z(rho), f'n_{key}': n_trials,
                    f'rho_partial_{key}': partial, f'z_partial_{key}': fisher_z(partial),
                    f'n_partial_{key}': n_partial})

    quintiles = []
    ranked = usable & np.isfinite(trial_values['mean'])
    da, lick = trial_values['mean'][ranked], first_lick_s[ranked]
    if len(da) >= 5:
        for quintile, indices in enumerate(np.array_split(np.argsort(da, kind='stable'), 5), 1):
            quintiles.append(dict(rec_id=recname, quintile=quintile,
                                  median_da=float(np.median(da[indices])),
                                  centred_first_lick_s=float(lick[indices].mean() - lick.mean())))
    return row, quintiles


#%% figure and report
def make_figure(quintiles):
    grouped = quintiles.groupby('quintile')
    x = grouped.median_da.median().to_numpy()
    y = grouped.centred_first_lick_s.mean().to_numpy()
    sem = grouped.centred_first_lick_s.sem().to_numpy()
    fig, ax = plt.subplots(figsize=(4.2, 3.5))
    ax.axhline(0, color='0.7', linewidth=0.8, zorder=0)
    ax.errorbar(x, y, yerr=sem, color='#228b22', marker='o', linewidth=1.5, capsize=3)
    ax.set_xlabel('Up-ACR mean dF/F change')
    ax.set_ylabel('First-lick time minus recording mean (s)')
    ax.spines[['top', 'right']].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIGURE_ROOT / 'first_lick_by_da.png', dpi=200, facecolor='white')
    plt.close(fig)
    return x, y, sem


def append_log(table, quintiles, curve):
    lines = [
        '', '## 2 December 2026: first-lick correlations with speed around run onset', '',
        f'I kept the trials, first-lick definition and responding rule of '
        f'analyse_first_lick_continuous.py ({table.n_first_lick_trials.sum()} trials, '
        f'{len(table)} recordings, {table.animal.nunique()} animals) and replaced the speed '
        f'covariate with mean speed over [-1, 1] s around run onset, taken from the 1 kHz '
        f'speed trace; {table.n_speed_missing.sum()} trials lacked the window. A is the '
        f'five-block held-out template coefficient with the training Up ACRs re-called in each '
        f'block and the template smoothed at sigma 3 frames, run on the same trials and '
        f'averaged over saved Up ACRs. Recordings with fewer than five usable blocks: '
        f'{int((table.n_folds_a < 5).sum())}. The fraction is the responding share of saved Up '
        f'ACRs kept on the trial.', '',
    ]
    subsets = (('All recordings', table),
               (f'Recordings with at least {MIN_UP} saved Up ACRs',
                table.loc[table.n_up_acr >= MIN_UP]))
    for subset_label, subset in subsets:
        lines.append(f'{subset_label}, n={len(subset)}:')
        for key, label in MEASURES:
            for prefix, kind in (('', 'Spearman'), ('partial_', 'partial Spearman given speed')):
                finite = subset.loc[np.isfinite(subset[f'z_{prefix}{key}'])]
                values = finite[f'z_{prefix}{key}'].to_numpy()
                low, median, high = median_iqr(values)
                rho = finite[f'rho_{prefix}{key}'].median()
                test = wilcoxon(values, alternative='two-sided')
                lines.append(
                    f'{label}, {kind}: median rho={rho:.9g}, Fisher-z median={median:.9g}, IQR '
                    f'[{low:.9g}, {high:.9g}]; two-sided Wilcoxon against 0 '
                    f'W={test.statistic:.9g}, p={test.pvalue:.12g}; n={len(values)} recordings, '
                    f'n={finite.animal.nunique()} animals.'
                )
        lines.append('')
    x, y, sem = curve
    cells = '; '.join(f'{da:.4g} dF/F: {value:+.3g} +/- {error:.2g} s'
                      for da, value, error in zip(x, y, sem))
    lines += [
        f'By Up mean dF/F change quintile (median quintile value: mean first-lick time minus '
        f'the recording mean, SEM across {quintiles.rec_id.nunique()} recordings): {cells}.', '',
        'Figure: figures/dlight_hotspots/first_lick_by_da.png.',
        'Per-recording results: outputs/da_hotspots/first_lick_revised.csv.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'first_lick_revised.csv'
    figure = FIGURE_ROOT / 'first_lick_by_da.png'
    for path in (output, figure):
        if path.exists():
            raise FileExistsError(path)
    rows, quintiles = [], []
    for recname in rec_list.recDLightDbh:
        row, values = recording_summary(recname)
        rows.append(row)
        quintiles.extend(values)
        print(f'{recname}: trials={row["n_first_lick_trials"]}, Up={row["n_up_acr"]}, '
              f'partial rho mean={row["rho_partial_mean"]:.6g}, A={row["rho_partial_a"]:.6g}',
              flush=True)
    table = pd.DataFrame(rows)
    quintiles = pd.DataFrame(quintiles)
    table.to_csv(output, index=False)
    curve = make_figure(quintiles)
    append_log(table, quintiles, curve)


if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
