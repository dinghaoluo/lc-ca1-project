'''
Created on Mon Nov 30 2026

plot first-lick time against centred Up-ACR response fraction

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
from threadpoolctl import threadpool_limits

from compare_early_late_aligned import load_recording, speed_vectors, valid_trials
from grid_response_test import quantify_grid_response


OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
N_SHUFFLE = 1000
SEED = 42


#%% recording quintiles
def recording_quintiles(recname):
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
    up_fraction = np.divide(
        responding[up].sum(axis=0),
        n_up,
        out=np.full(len(frames), np.nan),
        where=n_up > 0,
    )
    usable = (
        np.isfinite(first_lick_s)
        & np.isfinite(speed_values)
        & np.isfinite(up_fraction)
    )
    first_lick_s = first_lick_s[usable]
    up_fraction = up_fraction[usable]
    if len(up_fraction) < 5:
        return []
    centred = up_fraction - np.mean(up_fraction)
    order = np.argsort(first_lick_s)
    rows = []
    for quintile, indices in enumerate(np.array_split(order, 5), 1):
        rows.append(dict(
            rec_id=recname,
            quintile=quintile,
            median_first_lick_s=float(np.median(first_lick_s[indices])),
            mean_fraction_centered=float(np.mean(centred[indices])),
        ))
    return rows


#%% figure
def main():
    path = FIGURE_ROOT / 'first_lick_up_fraction.png'
    if path.exists():
        raise FileExistsError(path)
    rows = []
    for recname in rec_list.recDLightDbh:
        rows.extend(recording_quintiles(recname))
    quintiles = __import__('pandas').DataFrame(rows)
    groups = [
        quintiles.loc[quintiles.quintile.eq(quintile)]
        for quintile in range(1, 6)
    ]
    x = np.asarray([group.median_first_lick_s.median() for group in groups])
    y = np.asarray([group.mean_fraction_centered.mean() for group in groups])
    sem = np.asarray([
        group.mean_fraction_centered.std(ddof=1) / np.sqrt(len(group))
        for group in groups
    ])
    fig, ax = plt.subplots(figsize=(5.0, 4.0))
    ax.errorbar(x, y, yerr=sem, color='#228b22', marker='o',
                linewidth=1.5, capsize=3)
    ax.set_xlabel('First lick time (s)')
    ax.set_ylabel('Up-ACR response fraction, centred')
    ax.spines[['top', 'right']].set_visible(False)
    fig.tight_layout()
    FIGURE_ROOT.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=200, facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
