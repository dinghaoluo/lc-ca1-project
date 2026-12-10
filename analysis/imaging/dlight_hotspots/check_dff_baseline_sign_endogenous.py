'''
Created on Thu Dec 10 2026

check in the endogenous Dbh-dLight recordings whether the dF/F baseline sits at or below zero at the
run onsets of the saved Up test, and whether the run-onset change then has opposite signs in
corrected fluorescence and in dF/F, for saved Up and Other ACRs; recompute % Up without those ACRs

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

import compare_ctrl_stim_dlight as comparison
from grid_response_test import align_trials, keep_aligned_trials, trial_amplitudes
from validate_grid_response_test import RAW_ROOT, event_frames, load_inputs, recnames

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT


#%% per ACR
def recording_acrs(recname):
    traces, behaviour, profile, coords = load_inputs(recname)
    frames = event_frames(behaviour)[0]
    folder = (RAW_ROOT / 'regression_res_grid_free_dilation' / recname / 'single_trial_regression'
              / 'dilation_k=0')
    corrected = np.load(folder / 'corrected_dlight_trace.npy', mmap_mode='r')
    corrected = np.asarray(corrected[coords[:, 0], coords[:, 1], :], dtype=float)
    # the baseline the saved dF/F divides by, written by percentile_dff of common/utils_imaging.py
    saved_baseline = np.load(folder / 'baseline_corrected_dlight.npy', mmap_mode='r')
    saved_baseline = np.asarray(saved_baseline[coords[:, 0], coords[:, 1], :])
    # the trials the Up test keeps on the dF/F also set the trials of the fluorescence change
    aligned, keep = keep_aligned_trials(align_trials(traces, frames))
    aligned_f = align_trials(corrected, frames)
    aligned_f[~keep] = np.nan
    return pd.DataFrame(dict(
        rec_id=recname, animal=recname.split('-')[0], grid_y=coords[:, 0], grid_x=coords[:, 1],
        saved_up=profile['Up'].to_numpy(dtype=bool),
        min_f0=comparison.percentile_baseline(corrected)[:, frames].min(axis=1),
        min_saved_f0=saved_baseline[:, frames].min(axis=1),
        f_change=np.nanmean(trial_amplitudes(aligned_f)[0], axis=1),
        dff_change=np.nanmean(trial_amplitudes(aligned)[0], axis=1)))


#%% per recording
def recording_summary(acrs):
    rows = []
    for (rec_id, animal), recording in acrs.groupby(['rec_id', 'animal'], sort=False):
        flagged = recording.min_f0 <= 0
        finite = recording[['f_change', 'dff_change']].notna().all(axis=1)
        disagree = finite & (np.sign(recording.f_change) != np.sign(recording.dff_change))
        row = dict(rec_id=rec_id, animal=animal, n_acr=len(recording), n_finite=int(finite.sum()),
                   n_flagged=int(flagged.sum()),
                   n_flagged_saved_baseline=int((recording.min_saved_f0 <= 0).sum()),
                   n_disagree=int(disagree.sum()))
        for label, subset in (('up', recording.saved_up), ('other', ~recording.saved_up)):
            row[f'n_{label}'] = int(subset.sum())
            row[f'n_{label}_flagged'] = int((subset & flagged).sum())
            row[f'n_{label}_disagree'] = int((subset & disagree).sum())
        row['up_pct'] = 100 * recording.saved_up.mean()
        row['up_pct_without_flagged'] = (100 * recording.saved_up[~flagged].mean()
                                         if (~flagged).any() else np.nan)
        rows.append(row)
    return pd.DataFrame(rows)


#%% report
def iqr_text(values):
    q1, q3 = values.quantile([0.25, 0.75])
    return f'{values.median():.3g} [{q1:.3g}, {q3:.3g}]'


def append_log(acrs, table):
    change = table.up_pct_without_flagged - table.up_pct
    affected = table.loc[table.n_flagged > 0]
    lines = [
        '', '## 10 December 2026: sign of the dF/F baseline in the endogenous recordings', '',
        f'The {len(table)} Dbh-dLight recordings ({table.animal.nunique()} animals) and their '
        f'ACRs and run-onset trials are those of the saved Up flags (validate_grid_response_test.py, '
        f'valid non-edge ACRs). Their dF/F was not made by percentile_dff_cpu: percentile_dff in '
        f'Jingyu\'s common/utils_imaging.py wrote dff_corrected_dlight.npy and, beside it, '
        f'baseline_corrected_dlight.npy, a 20th-percentile filter over 9000 frames with reflect '
        f'padding; the floor on the baseline that its docstring describes is not in its code. As '
        f'asked, I took percentile_dff_cpu\'s baseline (percentile_baseline) of each ACR\'s '
        f'corrected trace at every run onset of the test and also read the saved baseline at the '
        f'same frames. The run-onset change is the Up test\'s amplitude (mean over [0, 1) s minus '
        f'mean over [-1, 0) s, averaged over the trials the test keeps), on the corrected '
        f'fluorescence and on the filtered dF/F the test uses.', '',
        f'Of {len(acrs)} ACRs ({int(acrs.saved_up.sum())} saved Up, '
        f'{int((~acrs.saved_up).sum())} Other), {table.n_flagged.sum()} have a baseline at or '
        f'below zero at one or more onsets ({table.n_up_flagged.sum()} Up, '
        f'{table.n_other_flagged.sum()} Other), in {len(affected)} recordings; the saved baseline '
        f'flags {table.n_flagged_saved_baseline.sum()}. The two changes disagree in sign in '
        f'{table.n_disagree.sum()} of {table.n_finite.sum()} ACRs with both changes '
        f'({table.n_up_disagree.sum()} Up, {table.n_other_disagree.sum()} Other); per recording '
        f'{iqr_text(100 * table.n_disagree / table.n_finite)}% of ACRs. % Up per recording is '
        f'{iqr_text(table.up_pct)} with all ACRs and {iqr_text(table.up_pct_without_flagged)} '
        f'without the flagged ones; it changes in {(change.abs() > 0).sum()} recordings, by at '
        f'most {change.abs().max():.3g} points.', '',
        'Per recording: outputs/da_hotspots/dff_baseline_sign_endogenous.csv; per ACR: '
        'outputs/da_hotspots/dff_baseline_sign_endogenous_per_acr.csv.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'dff_baseline_sign_endogenous.csv'
    per_acr_output = OUTPUT_ROOT / 'dff_baseline_sign_endogenous_per_acr.csv'
    for path in (output, per_acr_output):
        if path.exists():
            raise FileExistsError(path)
    # the recordings do not depend on each other, as in analyse_up_reliability_vs_trials.py
    with ProcessPoolExecutor(max_workers=6) as pool:
        acrs = pd.concat(pool.map(recording_acrs, recnames), ignore_index=True)
    table = recording_summary(acrs)
    acrs.to_csv(per_acr_output, index=False)
    table.to_csv(output, index=False)
    append_log(acrs, table)


if __name__ == '__main__':
    main()
