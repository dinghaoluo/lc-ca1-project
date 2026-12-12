'''
Created on Fri Dec 11 2026

rerun the slope of the weak and strong stimulation profiles with a predictor that shares no noise with
the response: weak half 1 on x, strong minus weak half 2 on y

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
from scipy.stats import theilslopes, wilcoxon
from threadpoolctl import threadpool_limits

import compare_ctrl_stim_dlight as comparison
from analyse_stim_sessions_valid_acrs import session_inputs, spread
from analyse_up_reliability_split import N_SPLITS
from analyse_weak_strong_stim import against_zero, event_groups
from up_fraction_ctrl_stim import SEED, SESSION_ROOT, stimulation_test

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
RANKINGS    = (('amplitude', ''), ('random', '_random'))
SLOPES      = (('ols', 'Least-squares slope'), ('theil_sen', 'Theil-Sen slope'))
# the columns of weak_strong_stim.csv that the slopes without an independent predictor must reproduce
SAVED       = {'previous_ols': 'slope', 'previous_theil_sen': 'slope_ts',
               'previous_ols_random': 'slope_random', 'previous_theil_sen_random': 'slope_ts_random'}


#%% one split of the ACRs, one direction
def slopes(predictor, subtracted, strong):
    # profiles as in analyse_weak_strong_stim.py: each amplitude over its mean across the ACRs that
    # are finite in all three groups, and no profile when a group mean is not above zero
    finite = np.isfinite(predictor) & np.isfinite(subtracted) & np.isfinite(strong)
    means = [amplitude[finite].mean() for amplitude in (predictor, subtracted, strong)]
    if not all(mean > 0 for mean in means):
        return dict(ols=np.nan, theil_sen=np.nan, reliability=np.nan)
    x, other = predictor[finite] / means[0], subtracted[finite] / means[1]
    y = strong[finite] / means[2] - other
    # split-half reliability of the predictor (covariance of the two weak half profiles over the variance
    # of half 1): the share of its variance that is signal, by which its slope is pulled toward zero
    return dict(ols=np.polyfit(x, y, 1)[0], theil_sen=theilslopes(y, x)[0],
                reliability=np.cov(x, other)[0, 1] / x.var(ddof=1))


#%% one session
def session_slopes(row):
    coords, grids, ctrl_frames, events, keep = session_inputs(row)
    stim_frames = events.onset_frame.to_numpy(dtype=int)
    response_start = 60 + int(round(row.max_stim_duration_s * comparison.SAMP_FREQ)) + 1
    traces = np.load(SESSION_ROOT / row.session / 'single_trial_regression' / 'dff_corrected_dlight.npy',
                     mmap_mode='r')
    traces = np.asarray(traces).reshape(comparison.GRID_N ** 2, -1)[grids[keep]]
    frame_mask = comparison.build_stim_mask(events, traces.shape[1])
    # the amplitude of an event does not depend on the other events, so a group's amplitude is the
    # mean of its events' columns, as stimulation_test would return it for the group
    event_amplitude = stimulation_test(traces, stim_frames, frame_mask, response_start)['trial_amplitude']

    n_acr, n_events = len(traces), len(stim_frames)
    half = n_acr // 2
    # the first two streams are those of analyse_weak_strong_stim.py; the third cuts the weak events
    rng, rng_random, rng_weak = (np.random.RandomState(SEED + shift) for shift in range(3))
    rows = []
    for split in range(N_SPLITS):
        order = rng.permutation(n_acr)
        halves = (order[:half], order[half:2 * half])
        random_score = rng_random.random_sample(n_events)
        for direction, (ranked, measured) in enumerate((halves, halves[::-1])):
            score = np.nanmean(event_amplitude[ranked], axis=0)
            measured_amplitude = event_amplitude[measured]
            for ranking, scores in (('amplitude', score), ('random', random_score)):
                weak, strong = event_groups(scores, np.arange(n_events))
                weak_amplitude = np.nanmean(measured_amplitude[:, weak], axis=1)
                strong_amplitude = np.nanmean(measured_amplitude[:, strong], axis=1)
                shuffled = weak[rng_weak.permutation(len(weak))]
                cut = len(weak) // 2
                first, second = (np.nanmean(measured_amplitude[:, events], axis=1)
                                 for events in (shuffled[:cut], shuffled[cut:2 * cut]))
                previous = slopes(weak_amplitude, weak_amplitude, strong_amplitude)
                independent = slopes(first, second, strong_amplitude)
                rows.append(dict(split=split, direction=direction, ranking=ranking, n_weak=len(weak),
                                 previous_ols=previous['ols'], previous_theil_sen=previous['theil_sen'],
                                 independent_ols=independent['ols'],
                                 independent_theil_sen=independent['theil_sen'],
                                 independent_reliability=independent['reliability']))
    splits = pd.DataFrame(rows)
    splits.insert(0, 'rec_id', row.session)
    splits.insert(1, 'animal', row.animal)
    return splits


def session_measures(splits):
    first = splits.iloc[0]
    result = dict(rec_id=first.rec_id, animal=first.animal, n_weak=first.n_weak)
    for ranking, suffix in RANKINGS:
        group = splits.loc[splits.ranking.eq(ranking)]
        for column in ('previous_ols', 'previous_theil_sen', 'independent_ols', 'independent_theil_sen',
                       'independent_reliability'):
            result[f'{column}{suffix}'] = group[column].mean()
    return result


#%% report
def paired(table, first, second):
    both = table.dropna(subset=[first, second])
    test = wilcoxon(both[first], both[second])
    return (f'weak/strong below random in {(both[first] < both[second]).sum()} of {len(both)}, '
            f'W={test.statistic:.6g}, p={test.pvalue:.3g}')


def append_log(table):
    lines = [
        '', '## 11 December 2026: weak and strong stimulation events, slope with an independent predictor', '',
        'The slope of the previous entry regresses (strong minus weak profile) on the weak profile, so '
        'the noise of the weak profile sits in the predictor and, reversed in sign, in the response. '
        'Here the weak events of each split-direction are cut at random into two halves (floor(m/2) '
        'events each, m the size of the weak group, one event out when m is odd), the profile of weak '
        'half 1 is the predictor and (strong minus weak half 2) the response, each profile being the '
        'amplitudes of its events averaged per ACR and divided by their mean across the B ACRs that '
        'are finite in all three groups. The ACR halves, the splits, the event groups and the random '
        f'ranking are those of the previous entry (RandomState({SEED}) for the ACR halves, '
        f'RandomState({SEED + 1}) for the random ranking), and the slopes of the previous entry are '
        'recomputed here and had to reproduce the saved ones before this entry was written, which they '
        f'did; the cut of the weak events is a third stream, RandomState({SEED + 2}). The same '
        'procedure on the random ranking, whose two groups differ only by chance, is the control. The '
        'noise of the predictor is now independent of the noise in the response, which removes the '
        'negative bias of the previous slope; the cost is a predictor with half the events, whose slope '
        'is pulled toward zero in proportion to its reliability. The reliability (covariance of the two '
        'weak half profiles over the variance of half 1) is an addition of mine, made before the run.', '',
    ]
    for column, label in SLOPES:
        lines.append(
            f'{label}, median [IQR] across sessions, against 0 ({table.rec_id.nunique()} sessions, '
            f'{table.animal.nunique()} animals): independent predictor, weak/strong '
            f'{against_zero(table[f"independent_{column}"])}; random ranking '
            f'{against_zero(table[f"independent_{column}_random"])}; weak/strong against random ranking '
            f'(paired): {paired(table, f"independent_{column}", f"independent_{column}_random")}. '
            f'Beside it, the slope with the weak profile as its own predictor: weak/strong '
            f'{against_zero(table[f"previous_{column}"])}; random ranking '
            f'{against_zero(table[f"previous_{column}_random"])}.')
    lines += [
        f'Reliability of the weak half profile (covariance of the two weak halves over the variance of '
        f'half 1), median [IQR] across sessions: weak/strong {spread(table.independent_reliability)}, '
        f'random ranking {spread(table.independent_reliability_random)}.', '',
        'Per session: outputs/da_hotspots/weak_strong_independent_slope.csv; per split: '
        'outputs/da_hotspots/weak_strong_independent_slope_splits.csv. No figure.', '']
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'weak_strong_independent_slope.csv'
    splits_output = OUTPUT_ROOT / 'weak_strong_independent_slope_splits.csv'
    for path in (output, splits_output):
        if path.exists():
            raise FileExistsError(path)
    valid = pd.read_csv(OUTPUT_ROOT / 'stim_sessions_valid.csv').set_index('rec_id')
    sessions = comparison.final_sessions()
    sessions = sessions.loc[sessions.session.isin(valid.index)]
    assert len(sessions) == len(valid)
    splits = []
    with ProcessPoolExecutor(max_workers=6, initializer=threadpool_limits, initargs=(1,)) as pool:
        jobs = [pool.submit(session_slopes, row) for _, row in sessions.iterrows()]
        for job in jobs:
            splits.append(job.result())
            print(splits[-1].rec_id.iloc[0], flush=True)
    splits = pd.concat(splits, ignore_index=True)
    table = pd.DataFrame([session_measures(group) for _, group in splits.groupby('rec_id', sort=False)])

    saved = pd.read_csv(OUTPUT_ROOT / 'weak_strong_stim.csv').set_index('rec_id').loc[table.rec_id]
    for column, saved_column in SAVED.items():
        assert np.allclose(table[column].to_numpy(), saved[saved_column].to_numpy(), equal_nan=True)
    splits.to_csv(splits_output, index=False)
    table.to_csv(output, index=False)
    append_log(table)


if __name__ == '__main__':
    main()
