'''
Created on Thu Dec 10 2026

rerun the stim-session Up fractions, held-out amplitude changes and split reliability on the ACRs
whose dF/F baseline stays above zero at every ctrl run onset and stimulation onset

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
from matplotlib.transforms import blended_transform_factory
from scipy.stats import wilcoxon
from threadpoolctl import threadpool_limits

import compare_ctrl_stim_dlight as comparison
from analyse_amplitude_up_other_change import LABELS, session_changes
from analyse_axon_response_vs_up import EXACT_P_NOTE, spearman_test
from analyse_stim_session_reliability import (RELATIONS, ctrl_snr, make_figure as make_relation_figure,
                                              pair_measures)
from analyse_up_reliability_split import PAIRS, ctrl_stim_tests, split_counts
from grid_response_test import classify_up, quantify_grid_response
from plot_panel_mean_shift_v2 import star_code
from up_fraction_ctrl_stim import N_DRAWS, N_SHUFFLE, SEED, SESSION_ROOT, stimulation_response

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
MIN_VALID   = 10
MEASURES    = (('up_in_b', 'Fraction of Up in A Up in B'),
               ('overlap_ratio', 'Observed / expected Up overlap'),
               ('normalised_overlap', 'Normalised Up overlap'))
# the ctrl-Up against ctrl-Other and ctrl-Other against % Up relations, in both definitions
CHANGE_RELATIONS = (('up_median_change', 'other_median_change'),
                    ('other_median_change', 'up_pct_change'),
                    ('up_acr_change', 'other_acr_change'),
                    ('other_acr_change', 'up_pct_change'))


#%% one session
def session_inputs(row):
    folder = SESSION_ROOT / row.session
    labels = pd.read_parquet(folder / f'{row.session}_per_acr_trial.parquet')
    coords = labels[['grid_y', 'grid_x']].drop_duplicates().to_numpy(dtype=int)
    grids = coords[:, 0] * comparison.GRID_N + coords[:, 1]
    ctrl_frames = comparison.ctrl_onsets(labels)
    events = comparison.load_events(row.session)
    corrected = np.load(folder / 'single_trial_regression' / 'corrected_dlight_trace.npy', mmap_mode='r')
    corrected = np.asarray(corrected.reshape(comparison.GRID_N ** 2, -1)[grids], dtype=float)
    keep = comparison.valid_acr_mask(corrected, ctrl_frames, events.onset_frame.to_numpy(dtype=int))
    return coords, grids, ctrl_frames, events, keep


def up_calls(row, grids, ctrl_frames, events):
    # the dLight half of session_summary in up_fraction_ctrl_stim.py, kept per ACR; each ACR is
    # tested against its own shuffle, so a subset of ACRs can be read off afterwards
    stim_frames = events.onset_frame.to_numpy(dtype=int)
    response_start = 60 + int(round(row.max_stim_duration_s * comparison.SAMP_FREQ)) + 1
    traces = np.load(SESSION_ROOT / row.session / 'single_trial_regression' / 'dff_corrected_dlight.npy',
                     mmap_mode='r')
    traces = np.asarray(traces).reshape(comparison.GRID_N ** 2, -1)[grids]
    stim_up = stimulation_response(traces, stim_frames,
                                   comparison.build_stim_mask(events, traces.shape[1]), response_start)[0]
    rng = np.random.RandomState(SEED)
    ctrl_up = []
    for _ in range(N_DRAWS):
        tested = quantify_grid_response(traces, rng.choice(ctrl_frames, len(stim_frames), replace=False),
                                        n_shuffle=N_SHUFFLE, seed=SEED)
        ctrl_up.append(classify_up(tested['amplitude'], tested['effect_size'],
                                   tested['shuffle_amplitude'], np.zeros(len(grids), dtype=bool))[0])
    return np.mean(ctrl_up, axis=0), stim_up


def split_measures(counts, n_acr):
    result = {}
    for pair, split in counts.groupby('pair'):
        values = pair_measures(split, n_acr)
        expected = split.n_up_a * split.n_up_b / n_acr
        result[f'{pair}_up_in_b'] = values['up_in_b']
        result[f'{pair}_overlap_ratio'] = (split.both.sum() / expected.sum()
                                           if expected.sum() > 0 else np.nan)
        result[f'{pair}_normalised_overlap'] = values['normalised_overlap']
    return result


def session_result(row, saved, held):
    coords, grids, ctrl_frames, events, keep = session_inputs(row)
    ctrl_up, stim_up = up_calls(row, grids, ctrl_frames, events)
    n_pairs = int(saved.n_ctrl_trials)
    # on all ACRs the stim calls must come back as saved, and so must the ctrl calls of a session
    # without a shared onset
    assert np.isclose(100 * stim_up.mean(), saved.dlight_stim_up_pct)
    if n_pairs == len(ctrl_frames):
        assert np.isclose(100 * ctrl_up.mean(), saved.dlight_ctrl_up_pct)
        control = saved[[f'{pair}_{measure}' for pair, _, _ in PAIRS for measure, _ in MEASURES]].to_dict()
    else:
        control = split_measures(split_counts(row, ctrl_frames)[0], len(grids))
    control['dlight_ctrl_up_pct'] = 100 * ctrl_up.mean()
    info = dict(rec_id=row.session, animal=row.animal, n_acr=len(grids), n_valid=int(keep.sum()),
                n_ctrl_trials=len(ctrl_frames), n_ctrl_pairs=n_pairs, n_stim_events=len(events))
    if info['n_valid'] < MIN_VALID:
        return info, control, None, None

    held = held.merge(pd.DataFrame(coords[keep], columns=['grid_y', 'grid_x']),
                      on=['grid_y', 'grid_x'], validate='one_to_one')
    assert len(held) == info['n_valid']
    split, n_acr, n_stim = split_counts(row, ctrl_frames, keep)
    result = dict(info, **session_changes(held))
    result.update(dlight_ctrl_up_pct=100 * ctrl_up[keep].mean(), dlight_stim_up_pct=100 * stim_up[keep].mean(),
                  n_per_set=n_stim // 2, ctrl_snr=ctrl_snr(row, ctrl_frames, keep)[0],
                  **split_measures(split, n_acr))
    split.insert(0, 'rec_id', row.session)
    split.insert(1, 'animal', row.animal)
    split.insert(2, 'n_acr', n_acr)
    return info, control, result, split


#%% figures
def panel_values(table):
    up = table[['rec_id', 'animal', 'dlight_ctrl_up_pct', 'dlight_stim_up_pct']] \
        .rename(columns={'dlight_ctrl_up_pct': 'ctrl', 'dlight_stim_up_pct': 'stim'})
    amplitude = table[['rec_id', 'animal', 'up_median_ctrl', 'up_median_stim']] \
        .rename(columns={'up_median_ctrl': 'ctrl', 'up_median_stim': 'stim'})
    return (('dLight % Up ACRs', up.dropna()), ('dLight response amplitude', amplitude.dropna()))


def make_panel_figure(table, path):
    figure, axes = plt.subplots(1, 3, figsize=(9.6, 3.4))
    for axis, (ylabel, panel) in zip(axes, panel_values(table)):
        axis.plot([0, 1], panel[['ctrl', 'stim']].to_numpy().T, color='0.75', linewidth=0.7)
        axis.plot([0, 1], panel[['ctrl', 'stim']].median(), 'ko-', linewidth=2)
        axis.text(0.5, 1.04, star_code(wilcoxon(panel.ctrl, panel.stim).pvalue),
                  transform=axis.transAxes, ha='center')
        axis.set_xticks([0, 1], ['ctrl', 'stim'])
        axis.set_ylabel(ylabel)
    for animal, group in table.groupby('animal'):
        axes[2].scatter(group.dlight_ctrl_up_pct, group.dlight_stim_up_pct, s=18, label=animal)
    axes[2].text(0.5, 1.04, star_code(spearman_test(table.dlight_ctrl_up_pct, table.dlight_stim_up_pct)[1]),
                 transform=axes[2].transAxes, ha='center')
    axes[2].set_xlabel('Ctrl % Up ACRs')
    axes[2].set_ylabel('Stim % Up ACRs')
    axes[2].legend(frameon=False, fontsize=7)
    for axis in axes:
        axis.spines[['top', 'right']].set_visible(False)
    figure.tight_layout()
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)


def make_split_figure(table, path):
    figure, axes = plt.subplots(1, len(MEASURES), figsize=(9.6, 3.6))
    for axis, (measure, ylabel) in zip(axes, MEASURES):
        values = table[[f'{pair}_{measure}' for pair, _, _ in PAIRS]].to_numpy()
        axis.plot(range(3), values.T, color='0.75', linewidth=0.6)
        axis.plot(range(3), np.nanmedian(values, axis=0), 'ko-', linewidth=2)
        if measure != 'normalised_overlap':
            transform = blended_transform_factory(axis.transData, axis.transAxes)
            for x, (_, _, test) in zip((0.5, 1.5), ctrl_stim_tests(table, measure)):
                axis.text(x, 1.03, star_code(test.pvalue), transform=transform, ha='center')
        if measure != 'up_in_b':
            axis.axhline(1 if measure == 'overlap_ratio' else 0, color='0.5', linestyle='--',
                         linewidth=0.8)
        axis.set_xticks(range(3), ['ctrl-ctrl', 'ctrl-stim', 'stim-stim'])
        axis.set_xlim(-0.3, 2.3)
        axis.set_ylabel(ylabel)
        axis.spines[['top', 'right']].set_visible(False)
    figure.tight_layout()
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)


def make_change_figure(table, path):
    figure, axes = plt.subplots(2, 2, figsize=(7, 6.6))
    for axis, (x, y) in zip(axes.flat, CHANGE_RELATIONS):
        finite = table.dropna(subset=[x, y])
        for animal, group in finite.groupby('animal'):
            axis.scatter(group[x], group[y], s=18, label=animal)
        axis.text(0.5, 1.03, star_code(spearman_test(finite[x], finite[y])[1]), transform=axis.transAxes,
                  ha='center')
        axis.axvline(0, color='0.5', linestyle='--', linewidth=0.8)
        axis.axhline(0, color='0.5', linestyle='--', linewidth=0.8)
        axis.set_xlabel(LABELS[x], fontsize=8)
        axis.set_ylabel(LABELS[y], fontsize=8)
        axis.spines[['top', 'right']].set_visible(False)
    axes.flat[0].legend(frameon=False, fontsize=8)
    figure.tight_layout()
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)


#%% report, each value with the all-ACR one in brackets
def spread(values):
    low, median, high = np.percentile(values.dropna(), [25, 50, 75])
    return f'{median:.3g} [{low:.3g}, {high:.3g}]'


def rank_text(table, x, y):
    finite = table.dropna(subset=[x, y])
    rho, pvalue = spearman_test(finite[x], finite[y])
    return f'rho={rho:.3g}, p={pvalue:.3g}, n={len(finite)}'


def paired_text(table, ctrl, stim):
    paired = table.dropna(subset=[ctrl, stim])
    test = wilcoxon(paired[ctrl], paired[stim])
    return (f'ctrl {spread(paired[ctrl])}, stim {spread(paired[stim])}, stim above ctrl in '
            f'{(paired[stim] > paired[ctrl]).sum()} of {len(paired)}, W={test.statistic:.6g}, '
            f'p={test.pvalue:.3g}')


def subset_text(table):
    ctrl_ctrl = table.ctrl_ctrl_normalised_overlap
    above = table.loc[ctrl_ctrl > ctrl_ctrl.median()].dropna(subset=['ctrl_stim_normalised_overlap'])
    test = wilcoxon(above.ctrl_stim_normalised_overlap, above.ctrl_ctrl_normalised_overlap)
    return (f'ctrl vs ctrl {above.ctrl_ctrl_normalised_overlap.median():.3g}, ctrl vs stim '
            f'{above.ctrl_stim_normalised_overlap.median():.3g}, W={test.statistic:.6g}, '
            f'p={test.pvalue:.3g}, n={len(above)}')


def both(function, valid, every, *arguments):
    return f'{function(valid, *arguments)} (all {function(every, *arguments)})'


def convention_text(every, control):
    columns = [('dlight_ctrl_up_pct', 'ctrl % Up')] + [
        (f'{pair}_{measure}', f'{pair.replace("_", " vs ")} {label}')
        for pair in ('ctrl_ctrl', 'ctrl_stim')
        for measure, label in (('up_in_b', 'Up in B'), ('overlap_ratio', 'observed/expected'),
                               ('normalised_overlap', 'normalised overlap'))]
    return '; '.join(f'{label} {every[column].median():.3g} to {control[column].median():.3g}'
                     for column, label in columns)


def append_log(valid, every, control, sessions):
    share = 100 * sessions.n_valid / sessions.n_acr
    left_out = sessions.loc[sessions.n_valid < MIN_VALID]
    left_text = ', '.join(f'{row.rec_id} ({row.n_valid} of {row.n_acr} valid)'
                          for row in left_out.itertuples())
    same = every.loc[valid.rec_id]
    # min_f0 there is the same minimum over the same onsets, so its positive ACRs are the valid ones
    per_acr = pd.read_csv(OUTPUT_ROOT / 'up_without_negative_baseline_per_acr.csv')
    kept = per_acr.loc[(per_acr.min_f0 > 0) & per_acr.rec_id.isin(valid.rec_id)]
    assert len(kept) == valid.n_valid.sum()
    lines = [
        '', '## 10 December 2026: stim-session analyses on valid ACRs', '',
        f'{comparison.EXCLUSION_NOTE} An ACR of a stim session is now valid only if percentile_baseline '
        f'of its corrected trace is above zero at every unique ctrl run onset and every stimulation '
        f'onset (valid_acr_mask in compare_ctrl_stim_dlight.py). {sessions.n_valid.sum()} of '
        f'{sessions.n_acr.sum()} ACRs are valid, per session {spread(share)}%. Sessions with fewer than '
        f'{MIN_VALID} valid ACRs are left out: {left_text}. That leaves {len(valid)} sessions '
        f'({valid.animal.nunique()} animals). Values below are on valid ACRs, with the all-ACR value of '
        f'the earlier entries ({len(every)} sessions) in brackets. Ctrl trials are now unique run '
        f'onsets; the all-ACR % Up and splits counted (trial, onset) pairs, which differ in '
        f'{(sessions.n_ctrl_pairs > sessions.n_ctrl_trials).sum()} sessions. On all ACRs, that change '
        f'alone moves the medians over {len(control)} sessions: '
        f'{convention_text(every.loc[control.index], control)}. The '
        f'held-out amplitudes already used unique onsets. On the {len(valid)} kept sessions alone the '
        f'all-ACR medians are ctrl % Up {same.dlight_ctrl_up_pct.median():.3g}, stim % Up '
        f'{same.dlight_stim_up_pct.median():.3g}, ctrl-Up amplitude ctrl {same.up_median_ctrl.median():.3g} '
        f'and stim {same.up_median_stim.median():.3g}.', '',
        f'A positive baseline is not a large one: {100 * (kept.min_f0 < 0.1 * kept.median_f).mean():.3g}% '
        f'of the valid ACRs of the kept sessions have a smallest onset baseline under a tenth of their '
        f'median fluorescence, and {(kept.stim_amplitude.abs() > 1).sum()} of {len(kept)} have a stim '
        f'amplitude above 1 dF/F (largest {kept.stim_amplitude.abs().max():.3g}). percentile_dff_cpu '
        f'also set its 5 SD outlier threshold over all ACRs of a session, invalid ones included; I used '
        f'the saved dF/F unchanged.', '',
        f'% Up and amplitude (panel_lc_stim_v4.png). % Up: '
        f'{both(paired_text, valid, every, "dlight_ctrl_up_pct", "dlight_stim_up_pct")}. Held-out ctrl-Up '
        f'amplitude: {both(paired_text, valid, every, "up_median_ctrl", "up_median_stim")}. Ctrl % Up '
        f'against stim % Up: {both(rank_text, valid, every, "dlight_ctrl_up_pct", "dlight_stim_up_pct")}.', '',
    ]
    for measure, label in MEASURES:
        parts = []
        for pair, _, _ in PAIRS:
            column = f'{pair}_{measure}'
            parts.append(f'{pair.replace("_", " vs ")} {both(spread, valid[column], every[column])}')
        text = f'{label}: {"; ".join(parts)}.'
        if measure != 'normalised_overlap':
            now, before = [{other: f'W={test.statistic:.6g}, p={test.pvalue:.3g}, n={len(paired)}'
                            for other, paired, test in ctrl_stim_tests(table, measure)}
                           for table in (valid, every)]
            text += ' Paired Wilcoxon of ctrl vs stim ' + '; '.join(
                f'against {other.replace("_", " vs ")} {value} (all {before[other]})'
                for other, value in now.items()) + '.'
        lines.append(text)
    lines.append('')
    # the first relation, ctrl against stim % Up, is reported with the panel above
    for x, y, xlabel, ylabel in RELATIONS[1:]:
        lines.append(f'{xlabel} against {ylabel[0].lower()}{ylabel[1:]}: '
                     f'{both(rank_text, valid, every, x, y)}.')
    lines.append(f'Sessions with ctrl vs ctrl normalised overlap above the median, ctrl vs stim against '
                 f'ctrl vs ctrl: {both(subset_text, valid, every)}.')
    lines.append('')
    for group in ('median_change', 'acr_change'):
        name = ('median stim minus median ctrl' if group == 'median_change'
                else 'median of ACR stim minus ctrl')
        parts = []
        for acrs, label in (('up', 'ctrl-Up'), ('other', 'ctrl-Other')):
            column = f'{acrs}_{group}'
            above = [f'above 0 in {(table[column] > 0).sum()} of {table[column].count()}'
                     for table in (valid, every)]
            parts.append(f'{label} {spread(valid[column])}, {above[0]} '
                         f'(all {spread(every[column])}, {above[1]})')
        lines.append(f'Amplitude change, {name}: {"; ".join(parts)}.')
    for x, y in CHANGE_RELATIONS:
        lines.append(f'{LABELS[x]} against {LABELS[y][0].lower()}{LABELS[y][1:]}: '
                     f'{both(rank_text, valid, every, x, y)}.')
    lines += [
        '', f'{EXACT_P_NOTE} Figures: figures/dlight_hotspots/panel_lc_stim_v4.png, '
        'up_reliability_split_valid.png, stim_session_reliability_valid.png and '
        'amplitude_up_other_change_valid.png. Per session: outputs/da_hotspots/stim_sessions_valid.csv; '
        'per-split counts: outputs/da_hotspots/up_reliability_split_counts_valid.csv.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% all-ACR values of the earlier analyses
def saved_values():
    def read(name):
        table = pd.read_csv(OUTPUT_ROOT / name)
        return table.loc[~table.rec_id.isin(comparison.EXCLUDED_SESSIONS)].set_index('rec_id')

    fraction = read('up_fraction_ctrl_stim.csv')[['animal', 'dlight_ctrl_up_pct', 'dlight_stim_up_pct']]
    amplitude = read('amplitude_ctrl_stim_dlight_up.csv')
    amplitude = amplitude.loc[amplitude.channel.eq('dlight'), ['median_ctrl', 'median_stim']] \
        .rename(columns={'median_ctrl': 'up_median_ctrl', 'median_stim': 'up_median_stim'})
    splits = read('up_reliability_split.csv')[[f'{pair}_{measure}' for pair, _, _ in PAIRS
                                              for measure, _ in MEASURES[:2]]]
    relations = read('stim_session_reliability.csv')[
        ['n_ctrl_trials', 'n_per_set', 'ctrl_snr'] + [f'{pair}_normalised_overlap' for pair, _, _ in PAIRS]]
    change = read('amplitude_up_other_change.csv')[
        ['up_median_change', 'other_median_change', 'up_acr_change', 'other_acr_change', 'up_pct_change']]
    every = fraction.join([amplitude, splits, relations, change])
    every['ctrl_up_pct'], every['stim_up_pct'] = every.dlight_ctrl_up_pct, every.dlight_stim_up_pct
    return every


#%% run
def main():
    output = OUTPUT_ROOT / 'stim_sessions_valid.csv'
    counts_output = OUTPUT_ROOT / 'up_reliability_split_counts_valid.csv'
    figures = [FIGURE_ROOT / name for name in ('panel_lc_stim_v4.png', 'up_reliability_split_valid.png',
                                               'stim_session_reliability_valid.png',
                                               'amplitude_up_other_change_valid.png')]
    for path in [output, counts_output] + figures:
        if path.exists():
            raise FileExistsError(path)
    every = saved_values()
    held = pd.read_csv(OUTPUT_ROOT / 'held_out_acr_amplitudes.csv')
    sessions, controls, results, counts = [], {}, [], []
    # the sessions do not depend on each other, as in analyse_up_reliability_vs_trials.py
    with ProcessPoolExecutor(max_workers=6, initializer=threadpool_limits, initargs=(1,)) as pool:
        jobs = [pool.submit(session_result, row, every.loc[row.session],
                            held.loc[held.rec_id.eq(row.session)])
                for _, row in comparison.final_sessions().iterrows()]
        for job in jobs:
            info, control, result, split = job.result()
            print(f'{info["rec_id"]}: {info["n_valid"]} of {info["n_acr"]} ACRs valid', flush=True)
            sessions.append(info)
            controls[info['rec_id']] = control
            if result is not None:
                results.append(result)
                counts.append(split)

    table = pd.DataFrame(results)
    table['up_pct_change'] = table.dlight_stim_up_pct - table.dlight_ctrl_up_pct
    table['ctrl_up_pct'], table['stim_up_pct'] = table.dlight_ctrl_up_pct, table.dlight_stim_up_pct
    pd.concat(counts).to_csv(counts_output, index=False)
    table.to_csv(output, index=False)
    make_panel_figure(table, figures[0])
    make_split_figure(table, figures[1])
    make_relation_figure(table, figures[2])
    make_change_figure(table, figures[3])
    control = pd.DataFrame.from_dict(controls, orient='index').astype(float)
    append_log(table, every, control, pd.DataFrame(sessions))


if __name__ == '__main__':
    main()
