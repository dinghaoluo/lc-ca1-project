'''
Created on Wed Dec 2 2026

simulate sparse single-trial responses in split-half Up ACRs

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

from analyse_acr_consistency_aligned import load_recording, event_frames
from grid_response_test import (align_trials, classify_up, keep_aligned_trials,
                                quantify_grid_response)

OUTPUT_ROOT   = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT   = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
N_SHUFFLE     = 1000
N_SIM         = 1000
SEED          = 42
PROBABILITIES = (1.0, 0.5, 0.25, 0.1)
NOISE_SOURCES = ('shuffle', 'baseline')


#%% simulation
def simulated_sds(observed, pool, rng):
    # one set of noise draws per ACR, shared by the four p values
    noise = np.stack([rng.choice(pool, len(observed), replace=False)
                      for _ in range(N_SIM)])
    result = {}
    for probability in PROBABILITIES:
        signal = (rng.random(noise.shape) < probability) * (observed.mean() / probability)
        result[probability] = float(np.median(np.std(noise + signal, axis=1, ddof=1)))
    return result


def direction_rows(traces, frames, baseline_change, keep, train_trials, held_trials, rng):
    tested = quantify_grid_response(traces, frames[train_trials],
                                    n_shuffle=N_SHUFFLE, seed=SEED)
    up, _ = classify_up(tested['amplitude'], tested['effect_size'],
                        tested['shuffle_amplitude'], np.zeros(len(traces), dtype=bool))
    del tested
    members = np.flatnonzero(up)
    if not len(members):
        return []
    # the shifts depend on the trial set only, so testing the Up subset changes no value
    held = quantify_grid_response(traces[members], frames[held_trials], n_shuffle=N_SHUFFLE,
                                  seed=SEED, return_single_trial=True)
    assert np.array_equal(held['keep'], keep[members][:, held_trials])

    rows = []
    for index, acr in enumerate(members):
        valid = held['keep'][index]
        observed = held['trial_amplitude'][index, valid]
        if len(observed) < 2:
            continue
        pools = {'shuffle': held['shuffle_single_trial_amplitude'][index, valid].ravel(),
                 'baseline': baseline_change[acr, held_trials][valid]}
        observed_sd = float(np.std(observed, ddof=1))
        for noise in NOISE_SOURCES:
            for probability, sd in simulated_sds(observed, pools[noise], rng).items():
                rows.append(dict(acr=acr, noise=noise, p=probability, n_trials=len(observed),
                                 mean_response=observed.mean(), observed_sd=observed_sd,
                                 simulated_sd=sd, sd_difference=observed_sd - sd,
                                 sd_ratio=observed_sd / sd))
    return rows


#%% one recording
def recording_table(recname):
    behaviour, profile, traces = load_recording(recname)
    frames = event_frames(behaviour)
    aligned, keep = keep_aligned_trials(align_trials(traces, frames))
    kept_trials = np.flatnonzero(np.any(keep, axis=0))
    baseline_change = aligned[:, :, 30:60].mean(axis=2) - aligned[:, :, 0:30].mean(axis=2)
    halves = np.array_split(np.random.RandomState(SEED).permutation(kept_trials), 2)
    rng = np.random.default_rng(SEED)
    rows = []
    for train_trials, held_trials in (halves, halves[::-1]):
        rows.extend(direction_rows(traces, frames, baseline_change, keep,
                                   train_trials, held_trials, rng))
    if not rows:
        return pd.DataFrame(), len(frames)

    # an ACR called Up in both directions takes the mean of its two held-out estimates
    table = pd.DataFrame(rows)
    grouped = table.groupby(['acr', 'noise', 'p'], sort=False)
    per_acr = grouped.mean().reset_index()
    per_acr['n_directions'] = grouped.size().to_numpy()
    coords = np.asarray(profile['roi_id'].tolist(), dtype=int)[per_acr.acr.to_numpy()]
    per_acr.insert(0, 'rec_id', recname)
    per_acr.insert(1, 'animal', recname.split('-')[0])
    per_acr.insert(2, 'roi_y', coords[:, 0])
    per_acr.insert(3, 'roi_x', coords[:, 1])
    return per_acr.drop(columns='acr'), len(frames)


#%% figure and report
def make_figure(table):
    subset = table.loc[table.noise.eq('shuffle')]
    values = [subset.loc[subset.p.eq(probability), 'sd_ratio'].to_numpy()
              for probability in PROBABILITIES]
    fig, ax = plt.subplots(figsize=(4.8, 3.5))
    parts = ax.violinplot(values, positions=range(len(values)), widths=0.8,
                          showextrema=False, points=200)
    for body in parts['bodies']:
        body.set(facecolor='#228b22', edgecolor='none', alpha=0.5)
    for position, group in enumerate(values):
        low, median, high = np.percentile(group, [25, 50, 75])
        ax.vlines(position, low, high, color='k', linewidth=3)
        ax.plot(position, median, 'o', color='white', markersize=3.5, zorder=3)
    ax.axhline(1, color='0.4', linewidth=0.8, linestyle='--', zorder=0)
    ax.set_xticks(range(len(values)), [f'{probability:g}' for probability in PROBABILITIES])
    ax.set_xlabel('Response probability p')
    ax.set_ylabel('Observed SD / simulated SD')
    ax.spines[['top', 'right']].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIGURE_ROOT / 'panel_sparse_simulation.png', dpi=200, facecolor='white')
    plt.close(fig)


def append_log(table, n_trials, n_recordings):
    n_acr = len(table[['rec_id', 'roi_y', 'roi_x']].drop_duplicates())
    n_both = int(table.loc[table.noise.eq('shuffle') & table.p.eq(1), 'n_directions'].eq(2).sum())
    lines = [
        '', '## 2 December 2026: sparse-response simulation', '',
        f'I used all {n_trials} valid trials from {n_recordings} recordings in '
        f'{table.animal.nunique()} animals with Jingyu\'s full-window NaN rule. Kept trials '
        f'were split at random (RandomState({SEED})), Up was called on one half with '
        f'Jingyu\'s test, and the other half gave each Up ACR its mean (mu) and SD of the '
        f'single-trial dF/F change; the halves were then swapped. Each simulation adds '
        f'Bernoulli(p) x mu / p to noise drawn without replacement, either from the ACR\'s '
        f'held-out circular-shift single-trial values (all trials x {N_SHUFFLE} shifts pooled) '
        f'or from its held-out baseline-window values (frames 30:60 minus 0:30), with {N_SIM} '
        f'simulations per ACR and the median simulated SD retained. The noise draws are shared '
        f'by the four p values. {n_acr} ACRs were Up in at least one half; the {n_both} called '
        f'Up in both take the mean of the two held-out estimates.', '',
    ]
    for noise in NOISE_SOURCES:
        for probability in PROBABILITIES:
            subset = table.loc[table.noise.eq(noise) & table.p.eq(probability)]
            low, median, high = np.percentile(subset.sd_difference, [25, 50, 75])
            ratio = np.median(subset.sd_ratio)
            recordings = subset.groupby(['rec_id', 'animal'])[['observed_sd', 'simulated_sd']].median()
            difference = recordings.observed_sd - recordings.simulated_sd
            test = wilcoxon(recordings.observed_sd, recordings.simulated_sd,
                            alternative='two-sided')
            lines.append(
                f'{noise} noise, p={probability:g}: observed minus simulated SD pooled over Up '
                f'ACRs median={median:.9g}, IQR [{low:.9g}, {high:.9g}], observed / simulated '
                f'median={ratio:.9g}; n={len(subset)} ACRs. Recording medians, observed against '
                f'simulated: median paired difference={difference.median():.9g}, observed above '
                f'simulated in {(difference > 0).sum()}; two-sided paired Wilcoxon '
                f'W={test.statistic:.9g}, p={test.pvalue:.12g}; n={len(recordings)} recordings, '
                f'n={recordings.index.get_level_values("animal").nunique()} animals.'
            )
    lines += [
        '',
        'The circular-shift noise is taken from the same trials with the response still in '
        'them, so its spread carries whatever the response contributes when it is moved into '
        'the two windows; the baseline noise is free of that but has only one value per trial.',
        '',
        'Figure (circular-shift noise): figures/dlight_hotspots/panel_sparse_simulation.png.',
        'Per-ACR results: outputs/da_hotspots/sparse_simulation.csv.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'sparse_simulation.csv'
    figure = FIGURE_ROOT / 'panel_sparse_simulation.png'
    for path in (output, figure):
        if path.exists():
            raise FileExistsError(path)
    tables, n_trials = [], 0
    for recname in rec_list.recDLightDbh:
        table, trials = recording_table(recname)
        tables.append(table)
        n_trials += trials
        shuffle = table.loc[table.noise.eq('shuffle') & table.p.eq(1)] if len(table) else table
        print(f'{recname}: {len(shuffle)} Up ACRs', flush=True)
    table = pd.concat(tables, ignore_index=True)
    table.to_csv(output, index=False)
    make_figure(table)
    append_log(table, n_trials, len(rec_list.recDLightDbh))


if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
