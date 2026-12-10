'''
Created on Thu Dec 10 2026

normalise the Up overlap of the ctrl and stim splits to its chance and ceiling, and relate the ctrl
reliability to trial numbers and signal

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

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from threadpoolctl import threadpool_limits

import compare_ctrl_stim_dlight as comparison
from analyse_axon_response_vs_up import EXACT_P_NOTE, spearman_test
from analyse_up_reliability_split import N_SPLITS, PAIRS, split_counts
from grid_response_test import align_trials, keep_aligned_trials, trial_amplitudes
from plot_panel_mean_shift_v2 import star_code
from up_fraction_ctrl_stim import SEED, SESSION_ROOT

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
RELATIONS   = (('ctrl_up_pct', 'stim_up_pct', 'Ctrl % Up ACRs', 'Stim % Up ACRs'),
               ('ctrl_up_pct', 'ctrl_ctrl_normalised_overlap', 'Ctrl % Up ACRs',
                'Ctrl vs ctrl normalised overlap'),
               ('ctrl_ctrl_normalised_overlap', 'ctrl_stim_normalised_overlap',
                'Ctrl vs ctrl normalised overlap', 'Ctrl vs stim normalised overlap'),
               ('n_ctrl_trials', 'ctrl_ctrl_normalised_overlap', 'Ctrl trials',
                'Ctrl vs ctrl normalised overlap'),
               ('n_per_set', 'ctrl_ctrl_normalised_overlap', 'Trials per set',
                'Ctrl vs ctrl normalised overlap'),
               ('ctrl_snr', 'ctrl_ctrl_normalised_overlap', 'Ctrl SNR, median over ACRs',
                'Ctrl vs ctrl normalised overlap'))


#%% measures of one pair over the splits
def pair_measures(split, n_acr):
    expected = split.n_up_a * split.n_up_b / n_acr
    # above chance over the most it could be above chance, summed over splits as the overlap
    # ratio was, since a single split has no ceiling to divide by when a set has no Up ACR
    span = (np.minimum(split.n_up_a, split.n_up_b) - expected).sum()
    return dict(up_in_b=(split.both / split.n_up_a.where(split.n_up_a > 0)).mean(),
                other_in_b=(split.other_up / split.n_other_a).mean(),
                normalised_overlap=(split.both - expected).sum() / span if span > 0 else np.nan)


def set_up_pct(split, n_acr):
    return 100 * (split.n_up_a + split.n_up_b).mean() / (2 * n_acr)


def ctrl_snr(row, ctrl_frames=None, keep=None):
    recname = row.session
    folder = SESSION_ROOT / recname
    labels = pd.read_parquet(folder / f'{recname}_per_acr_trial.parquet')
    coords = labels[['grid_y', 'grid_x']].drop_duplicates().to_numpy(dtype=int)
    grids = coords[:, 0] * comparison.GRID_N + coords[:, 1]
    if keep is not None:
        grids = grids[keep]
    if ctrl_frames is None:
        ctrl_frames = labels.loc[labels.condition.eq('ctrl'), ['trial_index', 'onset_frame']] \
            .drop_duplicates().onset_frame.to_numpy(dtype=int)
    traces = np.load(folder / 'single_trial_regression' / 'dff_corrected_dlight.npy', mmap_mode='r')
    traces = np.asarray(traces).reshape(comparison.GRID_N ** 2, -1)[grids]
    trial_amplitude = trial_amplitudes(keep_aligned_trials(align_trials(traces, ctrl_frames))[0])[0]
    count = np.isfinite(trial_amplitude).sum(axis=1)
    sem = np.nanstd(trial_amplitude, axis=1, ddof=1) / np.sqrt(count)
    snr = np.nanmean(trial_amplitude, axis=1) / sem
    return np.median(snr[np.isfinite(snr)]), len(ctrl_frames)


def session_row(row, saved):
    counts, n_acr, n_stim = split_counts(row)
    snr, n_ctrl = ctrl_snr(row)
    result = dict(rec_id=row.session, animal=row.animal, n_acr=n_acr, n_ctrl_trials=n_ctrl,
                  n_stim_events=n_stim, n_per_set=n_stim // 2, ctrl_snr=snr)
    for pair, split in counts.groupby('pair'):
        for measure, value in pair_measures(split, n_acr).items():
            result[f'{pair}_{measure}'] = value
            # the same splits as the saved table, or the rerun is a different experiment
            if measure != 'normalised_overlap':
                assert np.isclose(value, saved[f'{pair}_{measure}'], rtol=1e-12, equal_nan=True)
    for pair in ('ctrl_ctrl', 'stim_stim'):
        result[f'{pair}_set_up_pct'] = set_up_pct(counts.loc[counts.pair.eq(pair)], n_acr)
    counts.insert(0, 'rec_id', row.session)
    counts.insert(1, 'animal', row.animal)
    counts.insert(2, 'n_acr', n_acr)
    counts.insert(3, 'n_per_set', n_stim // 2)
    return result, counts


#%% figure and report
def make_figure(table, path):
    figure, axes = plt.subplots(2, 3, figsize=(10.5, 6.6))
    colours = {animal: f'C{i}' for i, animal in enumerate(sorted(table.animal.unique()))}
    for axis, (x, y, xlabel, ylabel) in zip(axes.flat, RELATIONS):
        finite = table.dropna(subset=[x, y])
        for animal, group in finite.groupby('animal'):
            axis.scatter(group[x], group[y], s=18, color=colours[animal], label=animal)
        _, pvalue = spearman_test(finite[x], finite[y])
        axis.text(0.5, 1.03, star_code(pvalue), transform=axis.transAxes, ha='center')
        if y == 'ctrl_stim_normalised_overlap':
            limits = [min(finite[x].min(), finite[y].min()), max(finite[x].max(), finite[y].max())]
            axis.plot(limits, limits, color='0.5', linestyle='--', linewidth=0.8)
            axis.axvline(finite[x].median(), color='0.5', linestyle=':', linewidth=0.8)
        axis.set_xlabel(xlabel)
        axis.set_ylabel(ylabel, fontsize=9)
        axis.spines[['top', 'right']].set_visible(False)
    axes.flat[0].legend(frameon=False, fontsize=8)
    figure.tight_layout()
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)


def spearman_line(table, x, y):
    finite = table.dropna(subset=[x, y])
    rho, pvalue = spearman_test(finite[x], finite[y])
    return (f'Spearman rho={rho:.3g}, p={pvalue:.3g}; n={len(finite)} sessions, '
            f'n={finite.animal.nunique()} animals')


def append_log(table):
    lines = [
        '', '## 10 December 2026: normalised Up overlap in the stim sessions', '',
        f'{comparison.EXCLUSION_NOTE} The splits are those of up_reliability_split.csv, rerun '
        f'through the same code (RandomState({SEED}) per session, {N_SPLITS} splits, n half the '
        f'stim event count); the Up-in-B and Other-in-B fractions match the saved table in every '
        f'session. The normalised overlap of a pair is (sum over splits of observed minus '
        f'expected) / (sum over splits of maximum minus expected), with expected the '
        f'hypergeometric Up count in A x Up count in B / ACR count and maximum the smaller of the '
        f'two Up counts, so 0 is chance and 1 means every Up ACR of the smaller set is Up in the '
        f'other; it is undefined when every split has a set with no Up ACR. Ctrl and stim % Up are '
        f'the saved values of up_fraction_ctrl_stim.csv (mean over 20 equal-number ctrl draws; all '
        f'stim events). Ctrl SNR is the median across ACRs of each ACR\'s mean ctrl trial '
        f'amplitude over all its kept ctrl trials divided by its SEM over those trials, with the '
        f'windows of quantify_grid_response. {EXACT_P_NOTE}', '',
    ]
    spread = []
    for pair, _, _ in PAIRS:
        values = table[f'{pair}_normalised_overlap'].dropna()
        low, median, high = np.percentile(values, [25, 50, 75])
        spread.append(f'{pair.replace("_", " vs ")} {median:.3g} [{low:.3g}, {high:.3g}], '
                      f'n={len(values)}')
    lines.append(f'Normalised overlap, median [IQR] across sessions: {"; ".join(spread)}.')
    for x, y, xlabel, ylabel in RELATIONS:
        lines.append(f'{xlabel} against {ylabel[0].lower()}{ylabel[1:]}: '
                     f'{spearman_line(table, x, y)}.')
    ctrl_ctrl = table.ctrl_ctrl_normalised_overlap
    above = table.loc[ctrl_ctrl > ctrl_ctrl.median()] \
        .dropna(subset=['ctrl_stim_normalised_overlap'])
    test = wilcoxon(above.ctrl_stim_normalised_overlap, above.ctrl_ctrl_normalised_overlap)
    lines += [
        f'Sessions with ctrl vs ctrl normalised overlap above the session median '
        f'({ctrl_ctrl.median():.3g}): ctrl vs ctrl median {above.ctrl_ctrl_normalised_overlap.median():.3g}, '
        f'ctrl vs stim median {above.ctrl_stim_normalised_overlap.median():.3g}; two-sided paired '
        f'Wilcoxon W={test.statistic:.6g}, p={test.pvalue:.3g}; n={len(above)} sessions, '
        f'n={above.animal.nunique()} animals.',
        '', 'Figure: figures/dlight_hotspots/stim_session_reliability.png.',
        'Per-session results: outputs/da_hotspots/stim_session_reliability.csv; per-split counts: '
        'outputs/da_hotspots/up_reliability_split_counts.csv.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'stim_session_reliability.csv'
    counts_output = OUTPUT_ROOT / 'up_reliability_split_counts.csv'
    figure = FIGURE_ROOT / 'stim_session_reliability.png'
    for path in (output, counts_output, figure):
        if path.exists():
            raise FileExistsError(path)
    saved = pd.read_csv(OUTPUT_ROOT / 'up_reliability_split.csv').set_index('rec_id')
    fraction = pd.read_csv(OUTPUT_ROOT / 'up_fraction_ctrl_stim.csv').set_index('rec_id')
    rows, counts = [], []
    for _, row in comparison.final_sessions().iterrows():
        result, session_counts = session_row(row, saved.loc[row.session])
        rows.append(result)
        counts.append(session_counts)
        print(f'{row.session}: normalised overlap, ctrl-ctrl '
              f'{result["ctrl_ctrl_normalised_overlap"]:.3g}, ctrl-stim '
              f'{result["ctrl_stim_normalised_overlap"]:.3g}, stim-stim '
              f'{result["stim_stim_normalised_overlap"]:.3g}', flush=True)
    table = pd.DataFrame(rows)
    table['ctrl_up_pct'] = fraction.dlight_ctrl_up_pct.reindex(table.rec_id).to_numpy()
    table['stim_up_pct'] = fraction.dlight_stim_up_pct.reindex(table.rec_id).to_numpy()
    pd.concat(counts).to_csv(counts_output, index=False)
    table.to_csv(output, index=False)
    make_figure(table, figure)
    append_log(table)


if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
