'''
Created on Wed Dec 9 2026

compare Up calls within and across ctrl and stim on equal numbers of trials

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
from matplotlib.transforms import blended_transform_factory
from scipy.stats import pearsonr, spearmanr, wilcoxon
from threadpoolctl import threadpool_limits

import compare_ctrl_stim_dlight as comparison
from grid_response_test import classify_up, quantify_grid_response
from plot_panel_mean_shift_v2 import star_code
from up_fraction_ctrl_stim import N_SHUFFLE, SEED, SESSION_ROOT, stimulation_test

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
N_SPLITS    = 20
# (pair, set A, set B); against stim the ctrl set is A, as in the overlap analysis
PAIRS       = (('ctrl_ctrl', 'ctrl 1', 'ctrl 2'), ('ctrl_stim', 'ctrl 1', 'stim 1'),
               ('stim_stim', 'stim 1', 'stim 2'))
MEASURES    = (('up_in_b', 'Fraction of Up in A Up in B'),
               ('other_in_b', 'Fraction of Other in A Up in B'),
               ('overlap_ratio', 'Observed / expected Up overlap'),
               ('amplitude_r', 'Amplitude r across ACRs'))
# a few ACRs per session sit far outside the rest in dF/F and can set a Pearson r on their own
CHECK       = ('amplitude_rho', 'Amplitude Spearman rho across ACRs')


#%% Up calls on disjoint sets
def up_call(tested):
    up, _ = classify_up(tested['amplitude'], tested['effect_size'], tested['shuffle_amplitude'],
                        np.zeros(len(tested['amplitude']), dtype=bool))
    return up, tested['amplitude']


def pair_counts(a, b):
    (up_a, amplitude_a), (up_b, amplitude_b) = a, b
    finite = np.isfinite(amplitude_a) & np.isfinite(amplitude_b)
    return dict(n_up_a=up_a.sum(), n_up_b=up_b.sum(), n_other_a=(~up_a).sum(),
                both=(up_a & up_b).sum(), other_up=(~up_a & up_b).sum(),
                amplitude_r=pearsonr(amplitude_a[finite], amplitude_b[finite])[0],
                amplitude_rho=spearmanr(amplitude_a[finite], amplitude_b[finite])[0])


def split_counts(row, ctrl_frames=None, keep=None):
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
    events = comparison.load_events(recname)
    stim_frames = events.onset_frame.to_numpy(dtype=int)
    response_start = 60 + int(round(row.max_stim_duration_s * comparison.SAMP_FREQ)) + 1
    traces = np.load(folder / 'single_trial_regression' / 'dff_corrected_dlight.npy', mmap_mode='r')
    traces = np.asarray(traces).reshape(comparison.GRID_N ** 2, -1)[grids]
    frame_mask = comparison.build_stim_mask(events, traces.shape[1])

    n = len(stim_frames) // 2
    rng = np.random.RandomState(SEED)
    counts = []
    for split in range(N_SPLITS):
        ctrl, stim = rng.permutation(ctrl_frames), rng.permutation(stim_frames)
        calls = {}
        for number, first in ((1, 0), (2, n)):
            calls[f'ctrl {number}'] = up_call(quantify_grid_response(
                traces, ctrl[first:first + n], n_shuffle=N_SHUFFLE, seed=SEED))
            calls[f'stim {number}'] = up_call(stimulation_test(
                traces, stim[first:first + n], frame_mask, response_start))
        counts += [dict(split=split, pair=pair, **pair_counts(calls[a], calls[b]))
                   for pair, a, b in PAIRS]
    return pd.DataFrame(counts), len(grids), len(stim_frames)


def session_row(row):
    counts, n_acr, n_stim = split_counts(row)
    result = dict(rec_id=row.session, animal=row.animal, n_acr=n_acr,
                  n_stim_events=n_stim, n_per_set=n_stim // 2)
    for pair, split in counts.groupby('pair'):
        expected = split.n_up_a * split.n_up_b / n_acr
        result[f'{pair}_splits_with_up_a'] = int((split.n_up_a > 0).sum())
        result[f'{pair}_up_in_b'] = (split.both / split.n_up_a.where(split.n_up_a > 0)).mean()
        result[f'{pair}_other_in_b'] = (split.other_up / split.n_other_a).mean()
        result[f'{pair}_overlap_ratio'] = (split.both.sum() / expected.sum()
                                           if expected.sum() > 0 else np.nan)
        result[f'{pair}_amplitude_r'] = split.amplitude_r.mean()
        result[f'{pair}_amplitude_rho'] = split.amplitude_rho.mean()
    return result


#%% figure and report
def ctrl_stim_tests(table, measure):
    tests = []
    for other in ('ctrl_ctrl', 'stim_stim'):
        paired = table[['animal', f'ctrl_stim_{measure}', f'{other}_{measure}']].dropna()
        tests.append((other, paired, wilcoxon(paired.iloc[:, 1], paired.iloc[:, 2])))
    return tests


def make_figure(table, path):
    figure, axes = plt.subplots(1, len(MEASURES), figsize=(12.4, 3.6))
    for axis, (measure, ylabel) in zip(axes, MEASURES):
        values = table[[f'{pair}_{measure}' for pair, _, _ in PAIRS]].to_numpy()
        axis.plot(range(3), values.T, color='0.75', linewidth=0.6)
        axis.plot(range(3), np.nanmedian(values, axis=0), 'ko-', linewidth=2)
        transform = blended_transform_factory(axis.transData, axis.transAxes)
        for x, (_, _, test) in zip((0.5, 1.5), ctrl_stim_tests(table, measure)):
            axis.text(x, 1.03, star_code(test.pvalue), transform=transform, ha='center')
        if measure == 'overlap_ratio':
            axis.axhline(1, color='0.5', linestyle='--', linewidth=0.8)
        axis.set_xticks(range(3), ['ctrl-ctrl', 'ctrl-stim', 'stim-stim'])
        axis.set_xlim(-0.3, 2.3)
        axis.set_ylabel(ylabel)
        axis.spines[['top', 'right']].set_visible(False)
    figure.tight_layout()
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)


def append_log(table):
    sizes = table.n_per_set
    lines = [
        '', '## 9 December 2026: reliability of Up calls within and across ctrl and stim', '',
        f'{comparison.EXCLUSION_NOTE} For each of the {len(table)} sessions '
        f'({table.animal.nunique()} animals) n is half the stim event count, rounded down '
        f'({sizes.min()} to {sizes.max()} events, median {sizes.median():g}). Each of {N_SPLITS} '
        f'splits (RandomState({SEED}) per session) permutes the ctrl trials and takes the first n '
        f'and the next n as two disjoint ctrl sets, and permutes the stim events and takes the '
        f'first n and the next n as the two stim halves; with an odd event count one event sits '
        f'out of each split. Up is called separately in each set with the tests of '
        f'up_fraction_ctrl_stim.py unchanged: quantify_grid_response on run onsets for ctrl, the '
        f'stimulation test with its inclusive mask and post-stimulation window for stim, '
        f'{N_SHUFFLE} circular shifts each and the 95th-percentile and effect-size rule. The pairs '
        f'are ctrl 1 against ctrl 2, ctrl 1 against stim 1, and stim 1 against stim 2, with A the '
        f'first set named. In each split I counted the Up ACRs of A that are Up in B and the Other '
        f'ACRs of A that are Up in B, and took the Pearson r across ACRs between the '
        f'trial-averaged amplitudes of A and B. Per session the two fractions and r are means over '
        f'splits (the Up fraction over splits with at least one Up ACR in A, as over the draws of '
        f'the overlap entry); observed over expected overlap is the overlap summed over splits '
        f'over the summed hypergeometric expectation (Up count in A x Up count in B / ACR count), '
        f'since the ratio of a single split is undefined whenever a set has no Up ACR. Fractions '
        f'use every saved ACR. The per-ACR dF/F amplitudes include a few ACRs per session far '
        f'outside the rest (numbers in the next entry), which can set a Pearson r across ACRs on '
        f'their own; the Up calls are not affected, since each ACR is tested against its own '
        f'shuffle. I added the Spearman rho across ACRs as a check after seeing those ACRs.', '',
    ]
    for measure, label in MEASURES + (CHECK,):
        spread = []
        for pair, _, _ in PAIRS:
            values = table[f'{pair}_{measure}'].dropna()
            low, median, high = np.percentile(values, [25, 50, 75])
            spread.append(f'{pair.replace("_", " vs ")} {median:.3g} [{low:.3g}, {high:.3g}], '
                          f'n={len(values)}')
        tests = [f'ctrl vs stim against {other.replace("_", " vs ")} W={test.statistic:.6g}, '
                 f'p={test.pvalue:.3g}, n={len(paired)} sessions, n={paired.animal.nunique()} '
                 f'animals' for other, paired, test in ctrl_stim_tests(table, measure)]
        lines.append(f'{label}, median [IQR] across sessions: {"; ".join(spread)}. Two-sided '
                     f'paired Wilcoxon: {"; ".join(tests)}.')
    no_up = table.loc[table.ctrl_ctrl_splits_with_up_a.eq(0), 'rec_id']
    if len(no_up):
        lines.append(f'{", ".join(no_up)} had no Up ACR in ctrl set 1 in any split.')
    lines += ['', 'Figure: figures/dlight_hotspots/up_reliability_split.png.',
              'Per-session results: outputs/da_hotspots/up_reliability_split.csv.', '']
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'up_reliability_split.csv'
    figure = FIGURE_ROOT / 'up_reliability_split.png'
    for path in (output, figure):
        if path.exists():
            raise FileExistsError(path)
    rows = []
    for _, row in comparison.final_sessions().iterrows():
        rows.append(session_row(row))
        print(f'{row.session}: Up in A Up in B, ctrl-ctrl {rows[-1]["ctrl_ctrl_up_in_b"]:.3g}, '
              f'ctrl-stim {rows[-1]["ctrl_stim_up_in_b"]:.3g}, '
              f'stim-stim {rows[-1]["stim_stim_up_in_b"]:.3g}', flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(output, index=False)
    make_figure(table, figure)
    append_log(table)


if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
