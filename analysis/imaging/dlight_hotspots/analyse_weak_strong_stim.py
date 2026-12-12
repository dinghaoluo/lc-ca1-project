'''
Created on Fri Dec 11 2026

compare the weak and the strong half of the stimulation events of each session, ranked on one half of
the valid ACRs and measured in the other half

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
from matplotlib.ticker import ScalarFormatter
from matplotlib.transforms import blended_transform_factory
from scipy.stats import spearmanr, theilslopes, wilcoxon
from threadpoolctl import threadpool_limits

import compare_ctrl_stim_dlight as comparison
from analyse_stim_sessions_valid_acrs import session_inputs, spread
from analyse_up_reliability_split import N_SPLITS, up_call
from plot_panel_mean_shift_v2 import star_code
from up_fraction_ctrl_stim import SEED, SESSION_ROOT, stimulation_test

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
# measured once per group; the rest of the measures belong to the pair of groups
GROUPED     = (('pct_up', '% Up ACRs'), ('common_amplitude', 'Median amplitude of common-Up ACRs'),
               ('cv', 'Profile CV'), ('gini', 'Profile Gini'))
PAIRED      = (('rho', 'Spearman rho, weak against strong profile'),
               ('slope', 'Slope of strong minus weak on weak'),
               ('slope_ts', 'Theil-Sen slope of strong minus weak on weak'),
               ('strength_ratio', 'Mean amplitude, strong over weak'))


#%% one split of the ACRs, one direction
def gini(values):
    # the non-negative values only, as in compare_roi_release_metrics.py
    values = np.sort(values[values >= 0])
    if len(values) == 0 or values.sum() == 0:
        return np.nan
    return 2 * np.sum(np.arange(1, len(values) + 1) * values) / (len(values) * values.sum()) \
        - (len(values) + 1) / len(values)


def event_groups(score, frames):
    # lower and upper half of the events by score; with an odd count the middle event sits out
    events = np.flatnonzero(np.isfinite(score))
    order = events[np.argsort(score[events], kind='stable')]
    half = len(order) // 2
    return frames[order[:half]], frames[order[len(order) - half:]]


def measure(traces, frame_mask, response_start, weak, strong):
    tests = [stimulation_test(traces, frames, frame_mask, response_start) for frames in (weak, strong)]
    (up_weak, amplitude_weak), (up_strong, amplitude_strong) = [up_call(tested) for tested in tests]
    common = up_weak & up_strong
    result = dict(n_common=int(common.sum()))
    for group, up, amplitude in (('weak', up_weak, amplitude_weak), ('strong', up_strong, amplitude_strong)):
        result[f'{group}_pct_up'] = 100 * up.mean()
        result[f'{group}_common_amplitude'] = np.median(amplitude[common]) if common.any() else np.nan

    # each ACR's amplitude over the mean across the ACRs of its group, on the ACRs finite in both
    finite = np.isfinite(amplitude_weak) & np.isfinite(amplitude_strong)
    mean_weak, mean_strong = amplitude_weak[finite].mean(), amplitude_strong[finite].mean()
    profile = dict(strength_ratio=np.nan, rho=np.nan, slope=np.nan, slope_ts=np.nan, weak_cv=np.nan,
                   strong_cv=np.nan, weak_gini=np.nan, strong_gini=np.nan)
    if mean_weak > 0 and mean_strong > 0:
        profile_weak = amplitude_weak[finite] / mean_weak
        profile_strong = amplitude_strong[finite] / mean_strong
        difference = profile_strong - profile_weak
        profile = dict(strength_ratio=mean_strong / mean_weak,
                       rho=spearmanr(profile_weak, profile_strong)[0],
                       slope=np.polyfit(profile_weak, difference, 1)[0],
                       slope_ts=theilslopes(difference, profile_weak)[0],
                       weak_cv=profile_weak.std(ddof=1), strong_cv=profile_strong.std(ddof=1),
                       weak_gini=gini(profile_weak), strong_gini=gini(profile_strong))
    return dict(result, **profile)


#%% one session
def session_result(row):
    coords, grids, ctrl_frames, events, keep = session_inputs(row)
    stim_frames = events.onset_frame.to_numpy(dtype=int)
    response_start = 60 + int(round(row.max_stim_duration_s * comparison.SAMP_FREQ)) + 1
    traces = np.load(SESSION_ROOT / row.session / 'single_trial_regression' / 'dff_corrected_dlight.npy',
                     mmap_mode='r')
    traces = np.asarray(traces).reshape(comparison.GRID_N ** 2, -1)[grids[keep]]
    frame_mask = comparison.build_stim_mask(events, traces.shape[1])
    whole = stimulation_test(traces, stim_frames, frame_mask, response_start)
    event_amplitude = whole['trial_amplitude']

    n_acr = len(traces)
    half = n_acr // 2
    rng, rng_random = np.random.RandomState(SEED), np.random.RandomState(SEED + 1)
    rows = []
    for split in range(N_SPLITS):
        order = rng.permutation(n_acr)
        halves = (order[:half], order[half:2 * half])
        # the control ranks the events at random on the same halves of ACRs
        random_score = rng_random.random_sample(len(stim_frames))
        for direction, (ranked, measured) in enumerate((halves, halves[::-1])):
            score = np.nanmean(event_amplitude[ranked], axis=0)
            for ranking, scores in (('amplitude', score), ('random', random_score)):
                weak, strong = event_groups(scores, stim_frames)
                rows.append(dict(split=split, direction=direction, ranking=ranking,
                                 n_events_group=len(weak),
                                 **measure(traces[measured], frame_mask, response_start, weak, strong)))
    splits = pd.DataFrame(rows)
    splits.insert(0, 'rec_id', row.session)
    splits.insert(1, 'animal', row.animal)
    return splits, int(keep.sum()), 100 * up_call(whole)[0].mean()


def session_measures(splits):
    first = splits.iloc[0]
    result = dict(rec_id=first.rec_id, animal=first.animal, n_events_group=first.n_events_group)
    for ranking, group in splits.groupby('ranking'):
        suffix = '' if ranking == 'amplitude' else '_random'
        for name in ('pct_up', 'common_amplitude', 'cv', 'gini'):
            for side in ('weak', 'strong'):
                result[f'{side}_{name}{suffix}'] = group[f'{side}_{name}'].mean()
        for name in ('rho', 'slope', 'slope_ts', 'strength_ratio'):
            result[f'{name}{suffix}'] = group[name].mean()
        result[f'splits_without_common_up{suffix}'] = int((group.n_common == 0).sum())
    return result


#%% tests and figure
def weak_strong_test(table, name, suffix=''):
    both = table.dropna(subset=[f'weak_{name}{suffix}', f'strong_{name}{suffix}'])
    test = wilcoxon(both[f'weak_{name}{suffix}'], both[f'strong_{name}{suffix}'])
    return both, test


def make_figure(table, path):
    figure, axes = plt.subplots(1, 4, figsize=(12.4, 3.6))
    for axis, (name, label) in zip(axes[:3], GROUPED[:3]):
        both, test = weak_strong_test(table, name)
        axis.plot(range(2), both[[f'weak_{name}', f'strong_{name}']].to_numpy().T, color='0.75', linewidth=0.6)
        axis.plot(range(2), both[[f'weak_{name}', f'strong_{name}']].median(), 'ko-', linewidth=2)
        axis.text(0.5, 1.03, star_code(test.pvalue), transform=blended_transform_factory(axis.transData,
                  axis.transAxes), ha='center')
        axis.set_xticks(range(2), ['weak', 'strong'])
        axis.set_xlim(-0.3, 1.3)
        axis.set_ylabel(label)
        # one session has a CV near 30 in the weak group, which would flatten the rest on a linear axis
        if name == 'cv':
            axis.set_yscale('log')
        axis.spines[['top', 'right']].set_visible(False)

    axis = axes[3]
    both = table.dropna(subset=['slope', 'slope_random'])
    axis.plot(range(2), both[['slope', 'slope_random']].to_numpy().T, color='0.75', linewidth=0.6)
    axis.plot(range(2), both[['slope', 'slope_random']].median(), 'ko-', linewidth=2)
    axis.axhline(0, color='0.5', linestyle='--', linewidth=0.8)
    transform = blended_transform_factory(axis.transData, axis.transAxes)
    axis.text(0, 1.03, star_code(wilcoxon(both.slope).pvalue), transform=transform, ha='center')
    axis.text(0.5, 1.03, star_code(wilcoxon(both.slope, both.slope_random).pvalue), transform=transform,
              ha='center')
    axis.set_xticks(range(2), ['weak / strong', 'random split'])
    axis.set_xlim(-0.3, 1.3)
    axis.set_ylabel('Slope of strong minus weak on weak')
    axis.set_yscale('symlog', linthresh=1)
    axis.set_yticks([-4, -2, -1, -0.5, 0])
    axis.yaxis.set_major_formatter(ScalarFormatter())
    axis.spines[['top', 'right']].set_visible(False)
    figure.tight_layout()
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)


def against_zero(values):
    values = values.dropna()
    test = wilcoxon(values)
    return (f'{spread(values)}, above 0 in {(values > 0).sum()} of {len(values)}, '
            f'W={test.statistic:.6g}, p={test.pvalue:.3g}')


def append_log(table, splits, n_acr):
    sizes = table.n_events_group
    lines = [
        '', '## 11 December 2026: weak and strong stimulation events', '',
        f'{comparison.EXCLUSION_NOTE} The {len(table)} kept sessions ({table.animal.nunique()} animals), '
        f'{n_acr.sum()} valid ACRs. In each of {N_SPLITS} splits (RandomState({SEED}) per session) the '
        f'valid ACRs are permuted and cut into two equal halves A and B (floor(n/2) each, one ACR sits '
        f'out when n is odd). The stimulation events are ranked by their mean response over the A ACRs, '
        f'the response being the amplitude of the amplitude panel (mean of the 1 s from the first frame '
        f'after the longest inclusive mask minus the mean of [-1, 0) s, dF/F) and the mean running over '
        f'the A ACRs that have a finite value for the event; the lower and the upper half of the '
        f'events are weak and strong ({sizes.median():g} events each, {sizes.min():g} to '
        f'{sizes.max():g}; the middle event sits out when the count is odd). Everything is measured in '
        f'the B ACRs, then A and B swap, and each session value is the mean over the {2 * N_SPLITS} '
        f'split-directions.', '',
        'In B, the stimulation Up test of up_fraction_ctrl_stim.py (stimulation_test, 1000 circular '
        'shifts, 95th percentile and effect-size rule) is run on the weak and on the strong events '
        'separately; the common-Up ACRs are those Up in both, and their median amplitude is taken in '
        'each group. The profile of a group is each B ACR\'s mean amplitude over the mean across the B '
        'ACRs of that group (ACRs finite in both groups; a split whose group mean is not above zero has '
        'no profile). CV is the SD of the profile over its mean (SD with ddof 1); the Gini follows '
        'compare_roi_release_metrics.py and takes the non-negative profile values only. The slope is the '
        'least-squares slope of (strong minus weak profile) on the weak profile across B ACRs.', '',
        'Three additions of mine, made before the run: the ratio of the mean amplitudes of the two '
        'groups across the B ACRs, to show how far apart the groups are; a control that ranks the '
        'events at random on the same halves of ACRs; and a Theil-Sen slope beside the least-squares '
        'one. Regressing strong '
        'minus weak on weak has a negative slope built in whenever the weak profile carries noise '
        '(the noise sits in both the predictor and, with its sign reversed, in the difference), so a '
        'negative slope cannot be read as weak ACRs gaining disproportionately without the slope of '
        'two groups that differ only by chance; a few ACRs per session also sit far outside the rest '
        'in dF/F and can set a least-squares slope on their own.', '',
    ]
    for name, label in GROUPED:
        both, test = weak_strong_test(table, name)
        control, control_test = weak_strong_test(table, name, '_random')
        lines.append(
            f'{label}, median [IQR] across sessions: weak {spread(both[f"weak_{name}"])}, strong '
            f'{spread(both[f"strong_{name}"])}, strong above weak in {(both[f"strong_{name}"] > both[f"weak_{name}"]).sum()} '
            f'of {len(both)}, paired Wilcoxon W={test.statistic:.6g}, p={test.pvalue:.3g}, n={len(both)} '
            f'(random ranking: weak {spread(control[f"weak_{name}_random"])}, strong '
            f'{spread(control[f"strong_{name}_random"])}, W={control_test.statistic:.6g}, '
            f'p={control_test.pvalue:.3g}, n={len(control)}).')
    for name, label in PAIRED[:3]:
        lines.append(f'{label}, median [IQR] across sessions, against 0: {against_zero(table[name])} '
                     f'(random ranking: {against_zero(table[f"{name}_random"])}).')
    lines.append(f'{PAIRED[3][1]}: {spread(table.strength_ratio)} (random ranking '
                 f'{spread(table.strength_ratio_random)}), n={table.strength_ratio.count()}.')
    for name, label in PAIRED[:3]:
        both = table.dropna(subset=[name, f'{name}_random'])
        test = wilcoxon(both[name], both[f'{name}_random'])
        lines.append(f'{label}, weak/strong against random ranking, paired: {spread(both[name])} against '
                     f'{spread(both[f"{name}_random"])}, W={test.statistic:.6g}, p={test.pvalue:.3g}, '
                     f'n={len(both)}.')
    empty = table[['splits_without_common_up', 'splits_without_common_up_random']].sum()
    lines += [
        f'Split-directions without a common-Up ACR: {int(empty.iloc[0])} of {len(splits.loc[splits.ranking.eq("amplitude")])}.',
        '', 'Figure: figures/dlight_hotspots/weak_strong_stim.png. Per session: '
        'outputs/da_hotspots/weak_strong_stim.csv; per split: outputs/da_hotspots/weak_strong_stim_splits.csv.', '']
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'weak_strong_stim.csv'
    splits_output = OUTPUT_ROOT / 'weak_strong_stim_splits.csv'
    figure = FIGURE_ROOT / 'weak_strong_stim.png'
    for path in (output, splits_output, figure):
        if path.exists():
            raise FileExistsError(path)
    valid = pd.read_csv(OUTPUT_ROOT / 'stim_sessions_valid.csv').set_index('rec_id')
    sessions = comparison.final_sessions()
    sessions = sessions.loc[sessions.session.isin(valid.index)]
    assert len(sessions) == len(valid)
    splits, n_acr, stim_up = [], [], []
    with ProcessPoolExecutor(max_workers=6, initializer=threadpool_limits, initargs=(1,)) as pool:
        jobs = [pool.submit(session_result, row) for _, row in sessions.iterrows()]
        for job in jobs:
            result, n, up = job.result()
            splits.append(result)
            n_acr.append(n)
            stim_up.append(up)
            print(f'{result.rec_id.iloc[0]}: {n} valid ACRs', flush=True)
    n_acr = pd.Series(n_acr, index=[frame.rec_id.iloc[0] for frame in splits])
    assert np.array_equal(n_acr.to_numpy(), valid.loc[n_acr.index, 'n_valid'].to_numpy())
    # the test on all events must give the saved stim % Up
    assert np.allclose(stim_up, valid.loc[n_acr.index, 'dlight_stim_up_pct'])
    splits = pd.concat(splits, ignore_index=True)

    table = pd.DataFrame([session_measures(group) for _, group in splits.groupby('rec_id', sort=False)])
    splits.to_csv(splits_output, index=False)
    table.to_csv(output, index=False)
    make_figure(table, figure)
    append_log(table, splits, n_acr)


if __name__ == '__main__':
    main()
