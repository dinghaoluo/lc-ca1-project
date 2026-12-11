'''
Created on Fri Dec 11 2026

simulate sparse single-trial responses in every endogenous Dbh-dLight ACR and follow the Up calls
on disjoint simulated trial sets as the number of trials grows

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
from threadpoolctl import threadpool_limits

from analyse_stim_session_reliability import pair_measures, set_up_pct
from analyse_stim_sessions_valid_acrs import spread
from analyse_up_reliability_split import N_SPLITS, pair_counts
from grid_response_test import classify_up, quantify_grid_response
from simulate_sparse_responses import N_SHUFFLE, PROBABILITIES, SEED
from validate_grid_response_test import event_frames, load_inputs, recnames

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
LEVELS      = ('10', '20', '40', 'half')
N_NULL      = N_SHUFFLE
MODELS      = tuple(f'p={p:g}' for p in PROBABILITIES)
CONTROL     = 'no response'
MEASURES    = (('set_up_pct', '% Up ACRs per set'),
               ('normalised_overlap', 'Normalised Up overlap'))


#%% simulated Up calls on disjoint trial sets
def recording_counts(recname):
    traces, behaviour, profile, _ = load_inputs(recname)
    frames = event_frames(behaviour)[0]
    tested = quantify_grid_response(traces, frames, n_shuffle=N_SHUFFLE, seed=SEED,
                                    return_single_trial=True)
    response, pooled, keep = tested['amplitude'], tested['pooled_std'], tested['keep']
    single = tested['shuffle_single_trial_amplitude']
    del tested
    n_acr = len(traces)
    sizes = {level: len(frames) // 2 if level == 'half' else int(level) for level in LEVELS}
    sizes = {level: n for level, n in sizes.items() if 2 * n <= len(frames)}

    rng = np.random.default_rng(SEED)
    null = {level: np.empty((n_acr, N_NULL)) for level in sizes}
    means = {(level, model): np.empty((N_SPLITS, 2, n_acr))
             for level in sizes for model in MODELS + (CONTROL,)}
    control_rng = np.random.default_rng(SEED + 1)
    for acr in range(n_acr):
        pool = single[acr, keep[acr]].ravel()
        # mu is itself a mean over the recorded trials and so carries their noise; the control
        # gives an ACR with no response at all a mu of that kind, from as many noise values
        empty = pool[control_rng.integers(0, len(pool), keep[acr].sum())].mean()
        for level, n in sizes.items():
            null[level][acr] = pool[rng.integers(0, len(pool), (N_NULL, n))].mean(axis=1)
            for split in range(N_SPLITS):
                # as in simulate_sparse_responses.py, one draw of noise serves the four p values
                noise = rng.choice(pool, 2 * n, replace=False)
                for model, p in zip(MODELS, PROBABILITIES):
                    simulated = noise + (rng.random(2 * n) < p) * (response[acr] / p)
                    means[level, model][split, :, acr] = simulated[:n].mean(), simulated[n:].mean()
                means[level, CONTROL][split, :, acr] = (noise[:n].mean() + empty,
                                                        noise[n:].mean() + empty)

    counts = []
    edge = np.zeros(n_acr, dtype=bool)
    for (level, model), sets in means.items():
        for split in range(N_SPLITS):
            # a simulated trial has no frames, so the effect size keeps the pooled SD of the
            # ACR's real baseline and response windows
            a, b = [(classify_up(amplitude, amplitude / pooled, null[level], edge)[0], amplitude)
                    for amplitude in sets[split]]
            counts.append(dict(rec_id=recname, animal=recname.split('-')[0], n_trials=len(frames),
                               n_acr=n_acr, level=level, set_size=sizes[level], model=model,
                               split=split,
                               **pair_counts(a, b)))
    return pd.DataFrame(counts)


def recording_measures(counts):
    rows = []
    for (recname, level, model), split in counts.groupby(['rec_id', 'level', 'model'], sort=False):
        first = split.iloc[0]
        rows.append(dict(rec_id=recname, animal=first.animal, n_trials=first.n_trials,
                         n_acr=first.n_acr, level=level, set_size=first.set_size, model=model,
                         set_up_pct=set_up_pct(split, first.n_acr),
                         **pair_measures(split, first.n_acr)))
    return pd.DataFrame(rows)


#%% figure and report
def groups(table, observed, models=MODELS):
    return [('observed', observed)] + [(model, table.loc[table.model.eq(model)]) for model in models]


def make_figure(table, observed, path):
    figure, axes = plt.subplots(1, len(MEASURES), figsize=(8.4, 3.5))
    colours = ['k'] + [plt.get_cmap('viridis')(x) for x in (0, 0.35, 0.65, 0.9)] + ['0.55']
    styles = ['-'] * (len(colours) - 1) + ['--']
    for axis, (measure, ylabel) in zip(axes, MEASURES):
        lines = zip(groups(table, observed, MODELS + (CONTROL,)), colours, styles)
        for position, ((label, values), colour, style) in enumerate(lines):
            grouped = values.groupby('level', sort=False)
            size = grouped.set_size.median()
            low, median, high = [grouped[measure].quantile(q) for q in (0.25, 0.5, 0.75)]
            order = [level for level in LEVELS if level in median.index]
            x = size[order].to_numpy() * 1.025 ** (position - 2.5)
            axis.errorbar(x, median[order], yerr=[(median - low)[order], (high - median)[order]],
                          color=colour, linestyle=style, marker='o', markersize=3.5, linewidth=1.4,
                          elinewidth=0.8, label=label)
        if measure == 'normalised_overlap':
            axis.axhline(0, color='0.5', linestyle='--', linewidth=0.8)
        half = observed.loc[observed.level.eq('half'), 'set_size'].median()
        axis.set_xscale('log', base=2)
        axis.set_xticks([10, 20, 40, half], ['10', '20', '40', f'half ({half:g})'])
        axis.set_xlabel('Trials per set')
        axis.set_ylabel(ylabel)
        axis.spines[['top', 'right']].set_visible(False)
    axes[0].legend(frameon=False, fontsize=7)
    figure.tight_layout()
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)


def append_log(table, observed):
    trials = table.drop_duplicates('rec_id')
    lines = [
        '', '## 11 December 2026: simulated Up reproducibility against trial number', '',
        f'{len(trials)} Dbh-dLight recordings ({table.animal.nunique()} animals), every valid '
        f'non-edge ACR ({trials.n_acr.sum()} in all), the run-onset trials and ACRs of the 10 '
        f'December observed curve. Each ACR keeps its observed mean run-onset response mu over all '
        f'trials and gets as noise its own single-trial values under the {N_SHUFFLE} circular '
        f'shifts, pooled over trials. A simulated trial is Bernoulli(p) x mu / p plus one value from '
        f'that pool, as in simulate_sparse_responses.py. For n = 10, 20, 40 and half the trials, '
        f'each of {N_SPLITS} splits draws 2n noise values without replacement (shared by the four p) '
        f'and cuts the simulated trials into sets A and B. An ACR is Up in a set if the mean of its '
        f'n simulated trials is above the 95th percentile of {N_NULL} means of n values drawn from '
        f'its pool (with replacement) and that mean over the ACR\'s real pooled SD is above 0.05, '
        f'since simulated trials have no frames to take a pooled SD from. default_rng({SEED}) per '
        f'recording. Observed values are those of up_reliability_vs_trials.csv, where each set has '
        f'its own circular-shift null.', '',
    ]
    for measure, label in MEASURES:
        for model, values in groups(table, observed, MODELS + (CONTROL,)):
            parts = []
            for level in LEVELS:
                subset = values.loc[values.level.eq(level), measure]
                name = 'half' if level == 'half' else f'n={level}'
                parts.append(f'{name} {spread(subset)}, {subset.count()} recordings')
            lines.append(f'{label}, {model}, median [IQR]: {"; ".join(parts)}.')
    lines += [
        '',
        f'Control, added after seeing the first recording: mu is the mean of as many pool values '
        f'as the ACR has kept trials (default_rng({SEED} + 1)), an ACR with no response whose mean '
        f'carries only sampling noise, with p = 1 and the same noise draws as the four models. It is '
        f'the dashed line of the figure. Because mu is the observed mean over the very trials the observed sets '
        f'are drawn from, the noise in it counts as a real difference between ACRs in the models; '
        f'the control shows how much overlap and % Up that alone produces.', '',
        'The models give a responding trial the same size of response every time and draw each '
        'ACR\'s noise on its own, so they hold no trial-to-trial gain shared between ACRs.', '',
        'Figure: figures/dlight_hotspots/overlap_vs_trials_models.png. Per recording, n and p: '
        'outputs/da_hotspots/overlap_vs_trials_models.csv; per-split counts: '
        'outputs/da_hotspots/overlap_vs_trials_models_counts.csv.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'overlap_vs_trials_models.csv'
    counts_output = OUTPUT_ROOT / 'overlap_vs_trials_models_counts.csv'
    figure = FIGURE_ROOT / 'overlap_vs_trials_models.png'
    for path in (output, counts_output, figure):
        if path.exists():
            raise FileExistsError(path)
    observed = pd.read_csv(OUTPUT_ROOT / 'up_reliability_vs_trials.csv', dtype={'level': str})
    observed = observed.loc[observed.level.isin(LEVELS)]
    counts = []
    with ProcessPoolExecutor(max_workers=4, initializer=threadpool_limits, initargs=(1,)) as pool:
        for recname, recording in zip(recnames, pool.map(recording_counts, recnames)):
            counts.append(recording)
            print(f'{recname}: {recording.n_acr.iloc[0]} ACRs', flush=True)
    counts = pd.concat(counts, ignore_index=True)
    table = recording_measures(counts)
    # the same recordings, ACRs and trial numbers as the observed curve
    paired = table.drop_duplicates(['rec_id', 'level']).merge(observed, on=['rec_id', 'level'],
                                                              validate='one_to_one')
    assert len(paired) == len(observed)
    for column in ('n_acr', 'n_trials', 'set_size'):
        assert np.array_equal(paired[f'{column}_x'], paired[f'{column}_y'])
    counts.to_csv(counts_output, index=False)
    table.to_csv(output, index=False)
    make_figure(table, observed, figure)
    append_log(table, observed)


if __name__ == '__main__':
    main()
