'''
Created on Sun Dec 13 2026

split the variance of the weak and strong stimulation maps into signal and trial noise, compare the
slope of strong minus weak on weak with the value proportional scaling would give, and set the overall
and common-Up amplitude increases side by side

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

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from threadpoolctl import threadpool_limits

import compare_ctrl_stim_dlight as comparison
from analyse_stim_sessions_valid_acrs import session_inputs, spread
from analyse_up_reliability_split import N_SPLITS
from analyse_weak_strong_independent_slope import slopes
from analyse_weak_strong_stim import event_groups
from up_fraction_ctrl_stim import SEED, SESSION_ROOT, stimulation_test

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
RANKINGS    = (('amplitude', ''), ('random', '_random'))


#%% maps of one split of the ACRs, one direction
def half_maps(amplitude, events, rng):
    order = events[rng.permutation(len(events))]
    cut = len(events) // 2
    return [np.nanmean(amplitude[:, part], axis=1) for part in (order[:cut], order[cut:2 * cut])]


def decompose(first, second):
    # the half difference holds no signal, so its spatial variance is the noise of the half average
    observed = np.var((first + second) / 2, ddof=1)
    noise = np.var((first - second) / 2, ddof=1)
    return observed, noise, np.cov(first, second)[0, 1] / np.var(first, ddof=1)


def measure(amplitude, weak, strong, rng_weak, rng_strong):
    weak_map = np.nanmean(amplitude[:, weak], axis=1)
    strong_map = np.nanmean(amplitude[:, strong], axis=1)
    w1, w2 = half_maps(amplitude, weak, rng_weak)
    s1, s2 = half_maps(amplitude, strong, rng_strong)
    finite = np.all(np.isfinite([w1, w2, s1, s2, strong_map]), axis=0)
    w, s, w1f, w2f, s1f, s2f = (values[finite] for values in (weak_map, strong_map, w1, w2, s1, s2))

    observed_w, noise_w, r_weak = decompose(w1f, w2f)
    observed_s, noise_s, r_strong = decompose(s1f, s2f)
    signal_w = observed_w - noise_w
    # the observed slope takes all weak events; with an odd count the halves hold one fewer
    noise_all = noise_w * 2 * (len(weak) // 2) / len(weak)
    g = s.mean() / w.mean() if w.mean() > 0 else np.nan
    normalised = slopes(w1, w2, strong_map)
    # the normalised profiles of slopes(), kept here for the pooled sums
    fin = np.isfinite(w1) & np.isfinite(w2) & np.isfinite(strong_map)
    means = [values[fin].mean() for values in (w1, w2, strong_map)]
    pieces = dict(cov_norm=np.nan, var_norm=np.nan, cov_halves_norm=np.nan)
    if all(mean > 0 for mean in means):
        x, other = w1[fin] / means[0], w2[fin] / means[1]
        pieces = dict(cov_norm=np.cov(x, strong_map[fin] / means[2] - other)[0, 1],
                      var_norm=np.var(x, ddof=1), cov_halves_norm=np.cov(x, other)[0, 1])
    both = np.isfinite(weak_map) & np.isfinite(strong_map)
    ratio = (strong_map[both].mean() / weak_map[both].mean()
             if weak_map[both].mean() > 0 and strong_map[both].mean() > 0 else np.nan)
    return dict(n_weak=len(weak), n_acr_used=int(finite.sum()), g=g, strength_ratio=ratio,
                beta_observed=np.polyfit(w, s - w, 1)[0],
                beta_expected=((g - 1) * signal_w - noise_all) / (signal_w + noise_all),
                cov_observed=np.cov(w, s - w)[0, 1], var_observed=np.var(w, ddof=1),
                numerator_expected=(g - 1) * signal_w - noise_all, denominator_expected=signal_w + noise_all,
                beta_independent_raw=np.polyfit(w1f, s - w2f, 1)[0],
                cov_independent_raw=np.cov(w1f, s - w2f)[0, 1], cov_halves=np.cov(w1f, w2f)[0, 1], **pieces,
                beta_independent_norm=normalised['ols'], r_norm=normalised['reliability'],
                r_weak=r_weak, r_strong=r_strong,
                variance_observed_weak=observed_w, variance_noise_weak=noise_w,
                variance_observed_strong=observed_s, variance_noise_strong=noise_s,
                map_mean_weak=((w1f + w2f) / 2).mean(), map_mean_strong=((s1f + s2f) / 2).mean(),
                overall_weak=np.median(w), overall_strong=np.median(s))


#%% one session
def session_splits(row):
    coords, grids, ctrl_frames, events, keep = session_inputs(row)
    stim_frames = events.onset_frame.to_numpy(dtype=int)
    response_start = 60 + int(round(row.max_stim_duration_s * comparison.SAMP_FREQ)) + 1
    traces = np.load(SESSION_ROOT / row.session / 'single_trial_regression' / 'dff_corrected_dlight.npy',
                     mmap_mode='r')
    traces = np.asarray(traces).reshape(comparison.GRID_N ** 2, -1)[grids[keep]]
    frame_mask = comparison.build_stim_mask(events, traces.shape[1])
    event_amplitude = stimulation_test(traces, stim_frames, frame_mask, response_start)['trial_amplitude']

    n_acr, n_events = len(traces), len(stim_frames)
    half = n_acr // 2
    # the streams of analyse_weak_strong_independent_slope.py (ACR halves, random ranking, weak halves)
    # and a fourth for the halves of the strong events
    rng, rng_random, rng_weak, rng_strong = (np.random.RandomState(SEED + shift) for shift in range(4))
    rows = []
    for split in range(N_SPLITS):
        order = rng.permutation(n_acr)
        halves = (order[:half], order[half:2 * half])
        random_score = rng_random.random_sample(n_events)
        for direction, (ranked, measured) in enumerate((halves, halves[::-1])):
            score = np.nanmean(event_amplitude[ranked], axis=0)
            for ranking, scores in (('amplitude', score), ('random', random_score)):
                weak, strong = event_groups(scores, np.arange(n_events))
                rows.append(dict(rec_id=row.session, animal=row.animal, split=split, direction=direction,
                                 ranking=ranking, **measure(event_amplitude[measured], weak, strong,
                                                            rng_weak, rng_strong)))
    return pd.DataFrame(rows)


def session_measures(splits):
    result = dict(rec_id=splits.rec_id.iloc[0], animal=splits.animal.iloc[0])
    for ranking, suffix in RANKINGS:
        group = splits.loc[splits.ranking.eq(ranking)]
        defined = group.dropna(subset=['beta_expected'])
        mean = group.mean(numeric_only=True)
        values = dict(g=defined.g.mean(), beta_observed=defined.beta_observed.mean(),
                      beta_expected=defined.beta_expected.mean(), r_weak=mean.r_weak,
                      r_strong=mean.r_strong, r_norm=mean.r_norm,
                      beta_independent_raw=mean.beta_independent_raw,
                      beta_independent_norm=mean.beta_independent_norm,
                      noise_share_weak=mean.variance_noise_weak / mean.variance_observed_weak,
                      noise_share_strong=mean.variance_noise_strong / mean.variance_observed_strong)
        for name, reliability in (('raw', 'r_weak'), ('norm', 'r_norm')):
            values[f'beta_corrected_{name}'] = (values[f'beta_independent_{name}'] / values[reliability]
                                                if values[reliability] > 0 else np.nan)
        # sums over the split-directions before dividing, so that a split in which one or two ACRs carry
        # the variance does not weigh as much as the rest
        values['beta_observed_pooled'] = defined.cov_observed.sum() / defined.var_observed.sum()
        values['beta_expected_pooled'] = (defined.numerator_expected.sum()
                                          / defined.denominator_expected.sum())
        for name, covariance, halves in (('raw', 'cov_independent_raw', 'cov_halves'),
                                         ('norm', 'cov_norm', 'cov_halves_norm')):
            total = group[halves].sum()
            values[f'beta_corrected_{name}_pooled'] = group[covariance].sum() / total if total > 0 else np.nan
        for side in ('weak', 'strong'):
            signal = mean[f'variance_observed_{side}'] - mean[f'variance_noise_{side}']
            values[f'cv_{side}'] = np.sqrt(mean[f'variance_observed_{side}']) / mean[f'map_mean_{side}']
            values[f'cv_corrected_{side}'] = (np.sqrt(signal) / mean[f'map_mean_{side}']
                                              if signal > 0 else np.nan)
        # the two increases over the same split-directions, those with a common-Up ACR
        common = group.dropna(subset=['weak_common_amplitude', 'strong_common_amplitude'])
        for name, weak, strong in (('overall', 'overall_weak', 'overall_strong'),
                                   ('common', 'weak_common_amplitude', 'strong_common_amplitude')):
            low, high = common[weak].mean(), common[strong].mean()
            values[f'{name}_weak'], values[f'{name}_strong'] = low, high
            values[f'{name}_increase'] = high / low - 1 if low > 0 else np.nan
        result.update({f'{key}{suffix}': value for key, value in values.items()})
    return result


#%% report
def paired(table, first, second, label=('first', 'second')):
    both = table.dropna(subset=[first, second])
    test = wilcoxon(both[first], both[second])
    return (f'{spread(both[first])} against {spread(both[second])}, {label[0]} above {label[1]} in '
            f'{(both[first] > both[second]).sum()} of {len(both)}, W={test.statistic:.6g}, '
            f'p={test.pvalue:.3g}')


def against_value(values, value=0):
    values = values.dropna()
    test = wilcoxon(values - value)
    return (f'{spread(values)}, above {value:g} in {(values > value).sum()} of {len(values)}, '
            f'W={test.statistic:.6g}, p={test.pvalue:.3g}')


def append_log(table, splits):
    undefined = splits.loc[splits.ranking.eq('amplitude'), 'g'].isna().sum()
    lines = [
        '', '## 13 December 2026: weak and strong stimulation maps, variance decomposition', '',
        f'{len(table)} kept sessions ({table.animal.nunique()} animals), valid ACRs, the ACR halves, event '
        f'groups and weak halves of the independent-predictor rerun (its normalised slopes and '
        f'reliabilities come back exactly), and each session value the mean over {2 * N_SPLITS} '
        f'split-directions. Maps are the raw mean amplitude per B ACR in dF/F. Halves of the weak events '
        f'(floor(m/2) each) give W1 and W2: the observed variance is that of (W1+W2)/2 across ACRs, the '
        f'noise that of (W1-W2)/2, the signal their difference; the strong events are halved the same way '
        f'(a fourth stream, RandomState({SEED + 3})). g is the mean strong amplitude over the mean weak '
        f'amplitude across the B ACRs, and beta_expected = ((g-1) var_signal - var_noise) / (var_signal + '
        f'var_noise), the slope of (strong minus weak) on weak that proportional scaling gives. The '
        f'observed slope uses all weak and all strong events, so for an odd m the noise in beta_expected '
        f'is scaled by 2 floor(m/2) / m. {undefined} of {(splits.ranking == "amplitude").sum()} '
        f'split-directions have a weak mean at or below zero and no g. The random ranking, run the same '
        f'way as a check on the formula, is an addition of mine made before the run.', '',
    ]
    for ranking, suffix, name in (('amplitude', '', 'Weak/strong'), ('random', '_random', 'Random ranking')):
        lines.append(f'{name}: g {spread(table[f"g{suffix}"])}; observed slope against beta_expected, '
                     f'{paired(table, f"beta_observed{suffix}", f"beta_expected{suffix}", ("observed", "expected"))}; '
                     f'share of the observed spatial variance that is noise, weak '
                     f'{spread(table[f"noise_share_weak{suffix}"])}, strong '
                     f'{spread(table[f"noise_share_strong{suffix}"])}.')
    dropped = int((table.r_weak <= 0).sum())
    lines.append('')
    lines.append(
        f'Pooled over the split-directions (covariances and variances summed before dividing). Added '
        f'before the full run, after a one-session trial gave an observed slope of 0.02 against an '
        f'expected -0.33 for the random ranking: a mean of per-split ratios need not equal the ratio of '
        f'the means where one or two ACRs carry the variance. Observed against beta_expected, weak/strong '
        f'{paired(table, "beta_observed_pooled", "beta_expected_pooled", ("observed", "expected"))}; '
        f'random ranking '
        f'{paired(table, "beta_observed_pooled_random", "beta_expected_pooled_random", ("observed", "expected"))}. '
        f'beta_corrected as the instrumental-variable slope cov(W1, S - W2) / cov(W1, W2), raw against '
        f'g - 1: {paired(table, "beta_corrected_raw_pooled", "g_minus_one", ("corrected", "g - 1"))}; on '
        f'the normalised profiles against 0: {against_value(table.beta_corrected_norm_pooled)}; random '
        f'ranking {against_value(table.beta_corrected_norm_pooled_random)}.')
    lines += [
        '',
        f'R = Cov(W1,W2)/Var(W1) across ACRs: weak {spread(table.r_weak)}, strong {spread(table.r_strong)} '
        f'(random ranking {spread(table.r_weak_random)} and {spread(table.r_strong_random)}); '
        f'{int((table.r_weak < 0.3).sum())} sessions have weak R below 0.3 and {dropped} at or below 0, '
        f'where no correction is defined.', '',
        f'beta_corrected = beta_independent / R, in raw units against g - 1 (its value under proportional '
        f'scaling): {paired(table, "beta_corrected_raw", "g_minus_one", ("corrected", "g - 1"))}. Raw '
        f'beta_independent before correction {spread(table.beta_independent_raw)}. On the normalised '
        f'profiles of the previous entry, where proportional scaling gives 0: beta_corrected '
        f'{against_value(table.beta_corrected_norm)}; random ranking '
        f'{against_value(table.beta_corrected_norm_random)}; beta_independent before correction '
        f'{against_value(table.beta_independent_norm)}.', '',
        f'Noise-corrected CV, sqrt(var_observed - var_noise) / mean, weak against strong: '
        f'{paired(table, "cv_corrected_weak", "cv_corrected_strong", ("weak", "strong"))}. Uncorrected '
        f'(sqrt(var_observed) / mean): {paired(table, "cv_weak", "cv_strong", ("weak", "strong"))}. Random '
        f'ranking, corrected: '
        f'{paired(table, "cv_corrected_weak_random", "cv_corrected_strong_random", ("weak", "strong"))}.', '',
        f'Amplitude increase, strong over weak minus 1, with the same medians over ACRs on the same trials '
        f'(split-directions with a common-Up ACR): all B ACRs against common-Up ACRs '
        f'{paired(table, "overall_increase", "common_increase", ("all", "common-Up"))}. Median amplitudes: '
        f'all ACRs weak {spread(table.overall_weak)}, strong {spread(table.overall_strong)}; common-Up '
        f'weak {spread(table.common_weak)}, strong {spread(table.common_strong)}. Random ranking: all '
        f'{spread(table.overall_increase_random)}, common-Up {spread(table.common_increase_random)}. '
        f'{int(table.overall_increase.isna().sum())} sessions have a weak all-ACR median at or below zero '
        f'and no overall increase.', '',
        'Per session: outputs/da_hotspots/weak_strong_variance.csv; per split: '
        'outputs/da_hotspots/weak_strong_variance_splits.csv. No figure.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'weak_strong_variance.csv'
    splits_output = OUTPUT_ROOT / 'weak_strong_variance_splits.csv'
    for path in (output, splits_output):
        if path.exists():
            raise FileExistsError(path)
    valid = pd.read_csv(OUTPUT_ROOT / 'stim_sessions_valid.csv').set_index('rec_id')
    sessions = comparison.final_sessions()
    sessions = sessions.loc[sessions.session.isin(valid.index)]
    assert len(sessions) == len(valid)
    with ProcessPoolExecutor(max_workers=6, initializer=threadpool_limits, initargs=(1,)) as pool:
        splits = pd.concat(pool.map(session_splits, [row for _, row in sessions.iterrows()]),
                           ignore_index=True)

    # the common-Up medians of the same splits and trials
    saved = pd.read_csv(OUTPUT_ROOT / 'weak_strong_stim_splits.csv')
    keys = ['rec_id', 'split', 'direction', 'ranking']
    splits = splits.merge(saved[keys + ['weak_common_amplitude', 'strong_common_amplitude', 'strength_ratio']],
                          on=keys, how='left', validate='one_to_one', suffixes=('', '_saved'))
    assert np.allclose(splits.strength_ratio, splits.strength_ratio_saved, equal_nan=True)
    splits = splits.drop(columns='strength_ratio_saved')

    table = pd.DataFrame([session_measures(group) for _, group in splits.groupby('rec_id', sort=False)])
    table['g_minus_one'] = table.g - 1
    previous = pd.read_csv(OUTPUT_ROOT / 'weak_strong_independent_slope.csv').set_index('rec_id').loc[table.rec_id]
    for suffix in ('', '_random'):
        assert np.allclose(table[f'beta_independent_norm{suffix}'], previous[f'independent_ols{suffix}'],
                           equal_nan=True)
        assert np.allclose(table[f'r_norm{suffix}'], previous[f'independent_reliability{suffix}'], equal_nan=True)
    splits.to_csv(splits_output, index=False)
    table.to_csv(output, index=False)
    append_log(table, splits)


if __name__ == '__main__':
    main()
