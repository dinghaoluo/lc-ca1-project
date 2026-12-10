'''
Created on Thu Dec 10 2026

recompute the ACR-mean strength of A146i-20250911-01 without its stim-Up ACRs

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

import numpy as np
import pandas as pd

import compare_ctrl_stim_dlight as comparison
from analyse_axon_response_vs_up import event_response
from up_fraction_ctrl_stim import N_DRAWS, SEED, SESSION_ROOT

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
SESSION     = 'A146i-20250911-01'


#%% ACR-mean strength over a subset of ACRs
def acr_mean_strength(row, leave_out):
    recname = row.session
    folder = SESSION_ROOT / recname
    labels = pd.read_parquet(folder / f'{recname}_per_acr_trial.parquet')
    coords = labels[['grid_y', 'grid_x']].drop_duplicates().to_numpy(dtype=int)
    grids = coords[:, 0] * comparison.GRID_N + coords[:, 1]
    grids = grids[~np.isin(grids, leave_out)]
    ctrl = labels.loc[labels.condition.eq('ctrl'), ['trial_index', 'onset_frame']].drop_duplicates()
    stim_frames = comparison.load_events(recname).onset_frame.to_numpy(dtype=int)
    # corrected fluorescence averaged over the ACRs, then dF/F, as in analyse_strength_vs_spatial.py
    corrected = np.load(folder / 'single_trial_regression' / 'corrected_dlight_trace.npy',
                        mmap_mode='r')
    mean_f = np.nanmean(corrected.reshape(comparison.GRID_N ** 2, -1)[grids], axis=0)
    # the rolling 20th percentile that percentile_dff_cpu divides by, checked as in
    # analyse_axon_response_vs_up.py, since leaving out bright ACRs lowers it
    baseline_min = pd.Series(mean_f).rolling(9000, center=True, min_periods=1).quantile(0.2).min()
    trace = comparison.percentile_dff_cpu(mean_f[None, :])[0]
    rng = np.random.RandomState(SEED)
    halves = np.array_split(rng.permutation(ctrl.onset_frame.drop_duplicates().to_numpy(dtype=int)), 2)
    draws = [half[rng.choice(len(half), len(stim_frames), replace=False)]
             for half in halves for _ in range(N_DRAWS)]
    stim = event_response(trace, stim_frames, row.max_stim_duration_s)
    ctrl_response = np.mean([event_response(trace, frames, 0) for frames in draws])
    return dict(n_acr=len(grids), n_stim_events=len(stim_frames), baseline_min=baseline_min,
                stim_response=stim, ctrl_response=ctrl_response, strength=stim - ctrl_response)


#%% report
def append_log(table, acrs, per_acr, rank, n_sessions):
    every, without = table.iloc[0], table.iloc[1]
    up = acrs.loc[acrs.stim_up.eq(1)]
    lines = [
        '', f'## 10 December 2026: {SESSION} strength without its stim-Up ACRs', '',
        f'In the maps entry above, {SESSION} ranks first by the ACR-mean strength and last by the '
        f'median over ACRs of the per-ACR strength ({per_acr:.3g}). Its {len(up)} stim-Up ACRs are '
        f'brighter than the rest (median corrected fluorescence {up.median_f.min():.3g} to '
        f'{up.median_f.max():.3g}, against {acrs.median_f.median():.3g} over all {len(acrs)} '
        f'ACRs), so they could carry the mean fluorescence while most ACRs dip. I recomputed the '
        f'ACR-mean strength as in analyse_strength_vs_spatial.py: corrected fluorescence averaged '
        f'over the ACRs, dF/F of that mean with percentile_dff_cpu, and the stim response over its '
        f'{every.n_stim_events} events minus the ctrl response averaged over the {2 * N_DRAWS} '
        f'equal-number draws. With all {every.n_acr} ACRs it reproduces the saved value: stim '
        f'{every.stim_response:.3g}, ctrl {every.ctrl_response:.3g}, strength '
        f'{every.strength:.3g}. Without the stim-Up ACRs '
        f'({", ".join(f"({acr.grid_y}, {acr.grid_x})" for acr in up.itertuples())}; '
        f'{without.n_acr} ACRs left): stim {without.stim_response:.3g}, ctrl '
        f'{without.ctrl_response:.3g}, strength {without.strength:.3g}, rank {rank} of '
        f'{n_sessions} against the saved strengths of the other sessions, which keep their own '
        f'stim-Up ACRs. The rolling 20th percentile that percentile_dff_cpu divides by stays above '
        f'zero in both (minimum {every.baseline_min:.3g} with all ACRs, {without.baseline_min:.3g} '
        f'without). These ACRs do not carry the ACR-mean strength, so its gap to the per-ACR '
        f'median lies in the other ACRs or in the pooling itself.', '',
        f'Per subset: outputs/da_hotspots/strength_without_stim_up_{SESSION.replace("-", "_")}.csv.',
        '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    name = SESSION.replace('-', '_')
    output = OUTPUT_ROOT / f'strength_without_stim_up_{name}.csv'
    if output.exists():
        raise FileExistsError(output)
    acrs = pd.read_csv(OUTPUT_ROOT / f'session_{name}_acrs.csv')
    up = acrs.loc[acrs.stim_up.eq(1)]
    leave_out = up.grid_y.to_numpy() * comparison.GRID_N + up.grid_x.to_numpy()
    row = comparison.final_sessions().set_index('session', drop=False).loc[SESSION]
    table = pd.DataFrame([dict(acrs='all', **acr_mean_strength(row, [])),
                          dict(acrs='without stim-Up', **acr_mean_strength(row, leave_out))])
    strengths = pd.read_csv(OUTPUT_ROOT / 'strength_vs_spatial.csv').set_index('rec_id').strength
    assert np.isclose(table.strength.iloc[0], strengths[SESSION])
    assert (table.baseline_min > 0).all()
    rank = 1 + int((strengths.drop(SESSION) > table.strength.iloc[1]).sum())
    per_acr = pd.read_csv(OUTPUT_ROOT / 'strength_median_acr.csv').set_index('rec_id')
    table.to_csv(output, index=False)
    append_log(table, acrs, per_acr.median_acr_strength[SESSION], rank, len(strengths))


if __name__ == '__main__':
    main()
