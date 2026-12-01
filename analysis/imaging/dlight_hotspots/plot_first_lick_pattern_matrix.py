'''
Created on Tue Dec 1 2026

plot first-lick quintile pattern correlation matrices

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
from threadpoolctl import threadpool_limits

import project_paths as pp
import rec_list

from compare_early_late_aligned import load_recording, speed_vectors, valid_trials
from grid_response_test import align_trials, keep_aligned_trials, trial_amplitudes


GROUPS = (('up', 'Up ACRs'), ('all', 'all valid ACRs'))


#%% correlations
def pearson(left, right):
    finite = np.isfinite(left) & np.isfinite(right)
    if finite.sum() < 3:
        return np.nan
    left = left[finite]
    right = right[finite]
    if np.ptp(left) == 0 or np.ptp(right) == 0:
        return np.nan
    return float(np.corrcoef(left, right)[0, 1])


def pattern_for_group(change, keep, group_mask, quintiles):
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
    return pattern[:, complete]


def correlation_matrix(pattern):
    matrix = np.full((5, 5), np.nan)
    for first in range(5):
        for second in range(first + 1, 5):
            matrix[first, second] = pearson(pattern[first], pattern[second])
            matrix[second, first] = matrix[first, second]
    return matrix


#%% one recording
def recording_patterns(recname):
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
    quintile_times = np.asarray([
        np.median(first_lick_s[usable][indices])
        for indices in quintiles
    ])
    change = change[:, usable]
    keep = keep[:, usable]
    matrices = {}
    for group, _ in GROUPS:
        group_mask = up if group == 'up' else np.ones(len(up), dtype=bool)
        pattern = pattern_for_group(change, keep, group_mask, quintiles)
        matrices[group] = correlation_matrix(pattern)
    return matrices, quintile_times


#%% figure
def make_figure(matrices, quintile_times):
    path = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT / 'first_lick_pattern_matrix.png'
    if path.exists():
        raise FileExistsError(path)
    finite = np.concatenate([
        matrix[np.isfinite(matrix)] for matrix in matrices.values()
    ])
    limit = max(abs(finite.min()), abs(finite.max()))
    figure, axes = plt.subplots(1, 2, figsize=(8.2, 3.9), constrained_layout=True)
    image = None
    labels = [f'{quintile}\n{time:.2f} s' for quintile, time in enumerate(quintile_times, 1)]
    for axis, (group, label) in zip(axes, GROUPS):
        image = axis.imshow(
            matrices[group], cmap='coolwarm', vmin=-limit, vmax=limit,
            interpolation='nearest',
        )
        axis.set_title(label)
        axis.set_xticks(range(5), labels=labels)
        axis.set_yticks(range(5), labels=labels)
        axis.set_xlabel('Quintile')
        axis.set_ylabel('Quintile')
    figure.colorbar(image, ax=axes, shrink=0.88)
    pp.DLIGHT_HOTSPOTS_FIGURE_ROOT.mkdir(parents=True, exist_ok=True)
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)


#%% run
def main():
    matrices = {group: [] for group, _ in GROUPS}
    quintile_times = []
    for recname in rec_list.recDLightDbh:
        recording_matrix, recording_times = recording_patterns(recname)
        for group, _ in GROUPS:
            matrices[group].append(recording_matrix[group])
        quintile_times.append(recording_times)
        print(f'{recname}: pattern matrix complete', flush=True)
    pooled = {
        group: np.nanmean(np.asarray(values), axis=0)
        for group, values in matrices.items()
    }
    pooled_times = np.nanmedian(np.asarray(quintile_times), axis=0)
    make_figure(pooled, pooled_times)


if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()\n