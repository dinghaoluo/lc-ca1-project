'''
Created on Sun Dec 13 2026

rerun the no-response model of simulate_overlap_vs_trials.py with each ACR's shuffle distribution
recentred at zero, and follow the shuffle mean of one recording against the number of shuffles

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
from scipy.stats import wilcoxon
from threadpoolctl import threadpool_limits

from analyse_stim_sessions_valid_acrs import spread
from analyse_up_reliability_split import N_SPLITS, pair_counts
from grid_response_test import (align_trials, classify_up, explicit_shift_amplitude, keep_aligned_trials,
                                quantify_grid_response)
from simulate_overlap_vs_trials import LEVELS, MEASURES, N_NULL, recording_measures
from simulate_sparse_responses import N_SHUFFLE, PROBABILITIES, SEED
from validate_grid_response_test import event_frames, load_inputs, recnames

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
# the first is the saved control, the second the one asked for, the third takes the response noise out too
VARIANTS    = (('no response', 'current no-response model', '0.55', '--'),
               ('recentred', 'shuffle recentred at zero', '#f28e2b', '-'),
               ('zero mu', 'recentred, mu = 0', '#2b7bba', '-'))
SCALING     = (1000, 4000, 16000)
N_SEEDS     = 10
# chosen before any result: the first recording of the list
SCALING_REC = recnames[0]


#%% the no-response model on the random stream of the original
def recording_counts(recname):
    traces, behaviour, profile, _ = load_inputs(recname)
    frames = event_frames(behaviour)[0]
    tested = quantify_grid_response(traces, frames, n_shuffle=N_SHUFFLE, seed=SEED,
                                    return_single_trial=True)
    pooled, keep = tested['pooled_std'], tested['keep']
    single = tested['shuffle_single_trial_amplitude']
    del tested
    n_acr = len(traces)
    sizes = {level: len(frames) // 2 if level == 'half' else int(level) for level in LEVELS}
    sizes = {level: n for level, n in sizes.items() if 2 * n <= len(frames)}

    rng, control_rng = np.random.default_rng(SEED), np.random.default_rng(SEED + 1)
    null = {level: np.empty((n_acr, N_NULL)) for level in sizes}
    means = {level: np.empty((N_SPLITS, 2, n_acr)) for level in sizes}
    empty, shift, width = np.empty(n_acr), np.empty(n_acr), np.empty(n_acr)
    for acr in range(n_acr):
        pool = single[acr, keep[acr]].ravel()
        empty[acr] = pool[control_rng.integers(0, len(pool), keep[acr].sum())].mean()
        shift[acr], width[acr] = pool.mean(), pool.std()
        for level, n in sizes.items():
            null[level][acr] = pool[rng.integers(0, len(pool), (N_NULL, n))].mean(axis=1)
            for split in range(N_SPLITS):
                noise = rng.choice(pool, 2 * n, replace=False)
                for _ in PROBABILITIES:
                    # the draws of the four response models, so that the stream stays that of the original
                    rng.random(2 * n)
                means[level][split, :, acr] = noise[:n].mean(), noise[n:].mean()

    counts = []
    edge = np.zeros(n_acr, dtype=bool)
    for level in sizes:
        for split in range(N_SPLITS):
            noise = means[level][split]
            # recentring takes the pool mean from every value drawn from the pool: the noise of a set,
            # mu and the null
            variants = {'no response': (noise + empty, null[level]),
                        'recentred': (noise + empty - 2 * shift, null[level] - shift[:, None]),
                        'zero mu': (noise - shift, null[level] - shift[:, None])}
            for name, (sets, null_values) in variants.items():
                a, b = [(classify_up(amplitude, amplitude / pooled, null_values, edge)[0], amplitude)
                        for amplitude in sets]
                counts.append(dict(rec_id=recname, animal=recname.split('-')[0], n_trials=len(frames),
                                   n_acr=n_acr, level=level, set_size=sizes[level], model=name,
                                   split=split, **pair_counts(a, b)))
    half = len(frames) // 2
    offsets = pd.DataFrame(dict(rec_id=recname, shuffle_mean=shift, mu_noise=empty - shift, pool_sd=width,
                                set_null_sd=width / np.sqrt(half)))
    return pd.DataFrame(counts), offsets


#%% shuffle mean against the number of shuffles
def shuffle_scaling(recname):
    traces, behaviour, _, _ = load_inputs(recname)
    frames = event_frames(behaviour)[0]
    aligned = keep_aligned_trials(align_trials(traces, frames))[0]
    # the shifts 1 to 179 are equally likely, so the expected shuffle mean of an ACR is its average
    # over them; over all 180 shifts it would be zero, so leaving out shift 0 gives -amplitude/179
    expected = np.mean([np.nanmean(explicit_shift_amplitude(aligned, s), axis=1) for s in range(1, 180)],
                       axis=0)
    rows = []
    for n_shuffle in SCALING:
        for seed in range(SEED, SEED + N_SEEDS):
            tested = quantify_grid_response(traces, frames, n_shuffle=n_shuffle, seed=seed)
            assert np.allclose(expected, -tested['amplitude'] / 179)
            shuffle = tested['shuffle_amplitude']
            mean = shuffle.mean(axis=1)
            # the sampling error of each ACR's shuffle mean, against which its distance from the
            # expected value is read; a bias left in the mean would raise the ratio with n_shuffle
            error = shuffle.std(axis=1) / np.sqrt(n_shuffle)
            rows.append(dict(rec_id=recname, n_shuffle=n_shuffle, seed=seed, n_acr=len(traces),
                             n_trials=len(frames), median_abs_mean=np.median(np.abs(mean)),
                             rms_z=np.sqrt(np.mean(((mean - expected) / error) ** 2)),
                             median_abs_expected=np.median(np.abs(expected)),
                             median_pool_sd=np.median(shuffle.std(axis=1))))
    return pd.DataFrame(rows)


#%% figure and report
def make_figure(table, path):
    figure, axes = plt.subplots(1, len(MEASURES), figsize=(8.4, 3.5))
    for axis, (measure, ylabel) in zip(axes, MEASURES):
        for position, (model, label, colour, style) in enumerate(VARIANTS):
            grouped = table.loc[table.model.eq(model)].groupby('level', sort=False)
            size = grouped.set_size.median()
            low, median, high = [grouped[measure].quantile(q) for q in (0.25, 0.5, 0.75)]
            order = [level for level in LEVELS if level in median.index]
            x = size[order].to_numpy() * 1.025 ** (position - 1)
            axis.errorbar(x, median[order], yerr=[(median - low)[order], (high - median)[order]],
                          color=colour, linestyle=style, marker='o', markersize=3.5, linewidth=1.4,
                          elinewidth=0.8, label=label)
        axis.axhline(5 if measure == 'set_up_pct' else 0, color='0.5', linestyle=':', linewidth=0.8)
        half = table.loc[table.level.eq('half'), 'set_size'].median()
        axis.set_xscale('log', base=2)
        axis.set_xticks([10, 20, 40, half], ['10', '20', '40', f'half ({half:g})'])
        axis.set_xlabel('Trials per set')
        axis.set_ylabel(ylabel)
        axis.spines[['top', 'right']].set_visible(False)
    axes[0].legend(frameon=False, fontsize=7)
    figure.tight_layout()
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)


def trend(table, model, measure):
    values = table.loc[table.model.eq(model)].pivot(index='rec_id', columns='level', values=measure)
    medians = '; '.join(f'n={level} {spread(values[level])}' if level != 'half' else
                        f'half {spread(values[level])}' for level in LEVELS)
    pair = values[['10', 'half']].dropna()
    test = wilcoxon(pair['10'], pair['half'])
    return (f'{medians}; half above n=10 in {(pair["half"] > pair["10"]).sum()} of {len(pair)} '
            f'recordings, W={test.statistic:.6g}, p={test.pvalue:.3g}')


def append_log(table, offsets, scaling):
    z_shift = (offsets.shuffle_mean / offsets.set_null_sd).abs()
    z_mu = (offsets.mu_noise / offsets.set_null_sd).abs()
    lines = [
        '', '## 13 December 2026: no-response model with a recentred shuffle distribution', '',
        f'The no-response control of the entry on simulated Up reproducibility, rerun on the same '
        f'random stream (its saved per-split counts come back exactly). Recentred means that the mean of '
        f'an ACR\'s pool of single-trial shuffle values is taken from the pool, so from the noise of '
        f'each simulated set, from mu and from the null, before the Up test. One addition of mine, made '
        f'before the run: the same with mu = 0, an ACR whose sets hold noise alone. '
        f'{table.rec_id.nunique()} recordings, {table.animal.nunique()} animals, {len(offsets)} ACRs; '
        f'medians [IQR] across recordings.', '',
    ]
    for measure, label in MEASURES:
        for model, name, _, _ in VARIANTS:
            lines.append(f'{label}, {name}: {trend(table, model, measure)}.')
        lines.append('')
    lines += [
        f'Size of the two offsets an ACR carries into every set, in SDs of the mean of a half-size set, '
        f'median [IQR] across ACRs: the shuffle mean {spread(z_shift)}; the sampling noise in mu '
        f'{spread(z_mu)}.', '',
        f'Shuffle mean against the number of shuffles, {scaling.rec_id.iloc[0]} ({scaling.n_acr.iloc[0]} '
        f'ACRs, {scaling.n_trials.iloc[0]} trials), median across ACRs in dF/F, averaged over {N_SEEDS} '
        f'seeds. The shifts are drawn from 1 to 179, so the expected shuffle mean is minus the observed '
        f'amplitude over 179 rather than zero (checked against all 179 shifts), median size '
        f'{scaling.median_abs_expected.iloc[0]:.3g}; the SD of the shuffle distribution is '
        f'{scaling.median_pool_sd.iloc[0]:.3g}. The ten seeds were added after a one-seed trial run of '
        f'this recording: every ACR gets the same shifts, so the ACRs of one seed do not average its '
        f'error out.', '',
    ]
    means = scaling.groupby('n_shuffle')[['median_abs_mean', 'rms_z']].mean()
    for n_shuffle, row in means.iterrows():
        lines.append(
            f'{n_shuffle} shuffles: |shuffle mean| {row.median_abs_mean:.3g}, '
            f'{row.median_abs_mean / means.median_abs_mean.iloc[0]:.3g} of the 1000-shuffle value '
            f'(1/sqrt(n) gives {np.sqrt(means.index[0] / n_shuffle):.3g}); RMS distance from the '
            f'expected value in sampling SEs {row.rms_z:.3g} (1 for sampling error alone).')
    lines += [
        '', 'Figure: figures/dlight_hotspots/overlap_vs_trials_no_response_recentred.png. Per recording: '
        'outputs/da_hotspots/overlap_vs_trials_recentred.csv; per split: '
        'overlap_vs_trials_recentred_counts.csv; scaling: shuffle_mean_scaling.csv.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'overlap_vs_trials_recentred.csv'
    counts_output = OUTPUT_ROOT / 'overlap_vs_trials_recentred_counts.csv'
    scaling_output = OUTPUT_ROOT / 'shuffle_mean_scaling.csv'
    figure = FIGURE_ROOT / 'overlap_vs_trials_no_response_recentred.png'
    for path in (output, counts_output, scaling_output, figure):
        if path.exists():
            raise FileExistsError(path)
    counts, offsets = [], []
    with ProcessPoolExecutor(max_workers=4, initializer=threadpool_limits, initargs=(1,)) as pool:
        for recname, (recording, offset) in zip(recnames, pool.map(recording_counts, recnames)):
            counts.append(recording)
            offsets.append(offset)
            print(f'{recname}: {recording.n_acr.iloc[0]} ACRs', flush=True)
    counts, offsets = pd.concat(counts, ignore_index=True), pd.concat(offsets, ignore_index=True)
    saved = pd.read_csv(OUTPUT_ROOT / 'overlap_vs_trials_models_counts.csv', dtype={'level': str})
    saved = saved.loc[saved.model.eq('no response')]
    keys = ['rec_id', 'level', 'split']
    again = counts.loc[counts.model.eq('no response')].merge(saved, on=keys, suffixes=('', '_saved'),
                                                            validate='one_to_one')
    assert len(again) == len(saved)
    for column in ('n_up_a', 'n_up_b', 'n_other_a', 'both', 'other_up'):
        assert np.array_equal(again[column], again[f'{column}_saved'])
    table = recording_measures(counts)
    scaling = shuffle_scaling(SCALING_REC)
    counts.to_csv(counts_output, index=False)
    table.to_csv(output, index=False)
    scaling.to_csv(scaling_output, index=False)
    make_figure(table, figure)
    append_log(table, offsets, scaling)


if __name__ == '__main__':
    main()
