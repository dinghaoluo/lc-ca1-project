'''
Created on Fri Dec 11 2026

test the ctrl-stim Up overlap of the stim sessions against zero and against the ctrl-ctrl overlap,
then recompute it within the dimmer and the brighter half of each session's valid ACRs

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
from analyse_stim_session_reliability import pair_measures
from analyse_stim_sessions_valid_acrs import session_inputs, spread
from analyse_up_reliability_split import up_call
from grid_response_test import quantify_grid_response
from up_fraction_ctrl_stim import N_SHUFFLE, SEED, SESSION_ROOT, stimulation_test

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
# 'baseline fluorescence' read as the F0 of dF/F, and as the median corrected fluorescence that the
# earlier brightness split (check_baseline_followups.py) used
SPLITS      = (('f0', 'baseline F0'), ('median_f', 'corrected fluorescence'))


#%% Up calls on all ctrl trials and all stimulation events, per valid ACR
def session_calls(row):
    coords, grids, ctrl_frames, events, keep = session_inputs(row)
    stim_frames = events.onset_frame.to_numpy(dtype=int)
    response_start = 60 + int(round(row.max_stim_duration_s * comparison.SAMP_FREQ)) + 1
    traces = np.load(SESSION_ROOT / row.session / 'single_trial_regression' / 'dff_corrected_dlight.npy',
                     mmap_mode='r')
    traces = np.asarray(traces).reshape(comparison.GRID_N ** 2, -1)[grids[keep]]
    frame_mask = comparison.build_stim_mask(events, traces.shape[1])
    ctrl_up = up_call(quantify_grid_response(traces, ctrl_frames, n_shuffle=N_SHUFFLE, seed=SEED))[0]
    stim_up = up_call(stimulation_test(traces, stim_frames, frame_mask, response_start))[0]
    return pd.DataFrame(dict(rec_id=row.session, animal=row.animal, grid_y=coords[keep, 0],
                             grid_x=coords[keep, 1], ctrl_up=ctrl_up, stim_up=stim_up))


def overlap(acrs):
    ctrl_up, stim_up = acrs.ctrl_up.to_numpy(bool), acrs.stim_up.to_numpy(bool)
    one = pd.DataFrame([dict(n_up_a=ctrl_up.sum(), n_up_b=stim_up.sum(), n_other_a=(~ctrl_up).sum(),
                             both=(ctrl_up & stim_up).sum(), other_up=(~ctrl_up & stim_up).sum())])
    return dict(n_acr=len(acrs), n_ctrl_up=int(ctrl_up.sum()), n_stim_up=int(stim_up.sum()),
                normalised_overlap=pair_measures(one, len(acrs))['normalised_overlap'])


def session_row(rec_id, session, full):
    whole = overlap(session)
    assert np.isclose(whole['normalised_overlap'], full.loc[rec_id, 'ctrl_stim_normalised_overlap'],
                      equal_nan=True)
    result = dict(rec_id=rec_id, animal=session.animal.iloc[0], n_acr=whole['n_acr'],
                  n_ctrl_up=whole['n_ctrl_up'], n_stim_up=whole['n_stim_up'],
                  normalised_overlap=whole['normalised_overlap'])
    for column, _ in SPLITS:
        bright = session[column] > session[column].median()
        for half, subset in (('dim', session.loc[~bright]), ('bright', session.loc[bright])):
            result.update({f'{column}_{half}_{key}': value for key, value in overlap(subset).items()})
    return result


#%% tests and report
def against_zero(values):
    values = values.dropna()
    test = wilcoxon(values)
    return (f'{spread(values)}, above 0 in {(values > 0).sum()} of {len(values)}, '
            f'W={test.statistic:.6g}, p={test.pvalue:.3g}, n={len(values)}')


def paired(table, first, second):
    both = table.dropna(subset=[first, second])
    test = wilcoxon(both[first], both[second])
    return (f'{spread(both[first])} against {spread(both[second])}, higher in '
            f'{(both[first] > both[second]).sum()} of {len(both)}, W={test.statistic:.6g}, '
            f'p={test.pvalue:.3g}, n={len(both)}')


def append_log(table, full):
    table = table.merge(full[['ctrl_ctrl_normalised_overlap']], left_on='rec_id', right_index=True)
    lines = [
        '', '## 11 December 2026: ctrl-stim Up overlap against chance and within brightness halves', '',
        f'The normalised ctrl-stim overlap of up_reliability_full_depth.csv (all unique ctrl trials '
        f'against all stimulation events, one comparison per session; {len(table)} kept sessions, '
        f'valid ACRs) tested with a two-sided Wilcoxon signed-rank test. Against 0, across the '
        f'sessions where it is defined (a session needs at least one ctrl-Up ACR): '
        f'{against_zero(table.normalised_overlap)}. Paired against the ctrl-ctrl value of the same '
        f'sessions (ctrl-stim then ctrl-ctrl): {paired(table, "normalised_overlap", "ctrl_ctrl_normalised_overlap")}.',
        '',
        f'The ctrl-Up set is small: {spread(table.n_ctrl_up)} ACRs per session against '
        f'{spread(table.n_stim_up)} stim-Up ACRs, out of {spread(table.n_acr)} valid ACRs.', '',
        'Brightness check: the valid ACRs of each session are split at the session median of a '
        'per-ACR brightness, the brighter half being the ACRs above it, and the whole-session Up calls '
        '(all ctrl trials, all stimulation events; the counts match the saved full-depth comparison) '
        'are read off per half, so the normalised overlap of a half has only that half as its ACR '
        'count. Baseline fluorescence is read two ways, as it could mean either: the F0 of dF/F '
        '(mean of the per-ACR median F0 at the unique ctrl onsets and at the stim onsets, f0_ctrl and '
        'f0_stim of dff_baseline_sign_per_acr.csv) and the median corrected fluorescence over the '
        'session (median_f of the same table, as in check_baseline_followups.py).', '',
    ]
    for column, label in SPLITS:
        dim, bright = f'{column}_dim_normalised_overlap', f'{column}_bright_normalised_overlap'
        lines += [
            f'Split at the median {label}: dimmer half {against_zero(table[dim])}; brighter half '
            f'{against_zero(table[bright])}. Dimmer against brighter (paired): '
            f'{paired(table, dim, bright)}. ctrl-Up ACRs per half {spread(table[f"{column}_dim_n_ctrl_up"])} '
            f'(dimmer) and {spread(table[f"{column}_bright_n_ctrl_up"])} (brighter).', '']
    lines += ['Per session: outputs/da_hotspots/ctrl_stim_overlap_chance.csv. No figure.', '']
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'ctrl_stim_overlap_chance.csv'
    if output.exists():
        raise FileExistsError(output)
    full = pd.read_csv(OUTPUT_ROOT / 'up_reliability_full_depth.csv').set_index('rec_id')
    counts = pd.read_csv(OUTPUT_ROOT / 'up_reliability_full_depth_counts.csv')
    saved = counts.loc[counts.pair.eq('ctrl_stim')].set_index('rec_id')
    sessions = comparison.final_sessions()
    sessions = sessions.loc[sessions.session.isin(full.index)]
    assert len(sessions) == len(full)
    with ProcessPoolExecutor(max_workers=6, initializer=threadpool_limits, initargs=(1,)) as pool:
        jobs = [pool.submit(session_calls, row) for _, row in sessions.iterrows()]
        acrs = []
        for job in jobs:
            acrs.append(job.result())
            print(f'{acrs[-1].rec_id.iloc[0]}: {len(acrs[-1])} valid ACRs', flush=True)
    acrs = pd.concat(acrs, ignore_index=True)

    fluorescence = pd.read_csv(OUTPUT_ROOT / 'dff_baseline_sign_per_acr.csv')
    fluorescence['f0'] = fluorescence[['f0_ctrl', 'f0_stim']].mean(axis=1)
    acrs = acrs.merge(fluorescence[['rec_id', 'grid_y', 'grid_x', 'f0', 'median_f']],
                      on=['rec_id', 'grid_y', 'grid_x'], how='left', validate='one_to_one')
    assert acrs[['f0', 'median_f']].notna().all().all()

    rows = []
    for rec_id, session in acrs.groupby('rec_id', sort=False):
        counts_saved = saved.loc[rec_id]
        assert (session.ctrl_up.sum(), session.stim_up.sum(), (session.ctrl_up & session.stim_up).sum()) \
            == (counts_saved.n_up_a, counts_saved.n_up_b, counts_saved.both)
        rows.append(session_row(rec_id, session, full))
    table = pd.DataFrame(rows)
    table.to_csv(output, index=False)
    append_log(table, full)


if __name__ == '__main__':
    main()
