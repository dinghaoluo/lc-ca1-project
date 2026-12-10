'''
Created on Thu Dec 10 2026

compare the stim minus ctrl change of each A146i-20250911-01 ACR in corrected fluorescence with the
same change in dF/F, and count the ACRs that carry the change of the ACR-mean fluorescence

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
from plot_largest_strength_session import SESSION, acr_changes, session_inputs
from up_fraction_ctrl_stim import N_DRAWS, SESSION_ROOT

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT


#%% changes per ACR
def acr_table(row):
    coords, ctrl, events, dff = session_inputs(row)
    corrected = np.load(SESSION_ROOT / row.session / 'single_trial_regression'
                        / 'corrected_dlight_trace.npy', mmap_mode='r')
    corrected = np.asarray(corrected.reshape(comparison.GRID_N ** 2, -1)
                           [coords[:, 0] * comparison.GRID_N + coords[:, 1]], dtype=float)
    table = pd.DataFrame(dict(
        grid_y=coords[:, 0], grid_x=coords[:, 1],
        # the rolling 20th percentile that percentile_dff_cpu divides by; at or below zero it
        # flips the sign of a change in dF/F
        f0_min=[pd.Series(trace).rolling(9000, center=True, min_periods=1).quantile(0.2).min()
                for trace in corrected],
        f_change=acr_changes(corrected, ctrl, events, row.max_stim_duration_s),
        dff_change=acr_changes(dff, ctrl, events, row.max_stim_duration_s)))
    return table, corrected, ctrl, events


def removal_curve(table, corrected, ctrl, events, max_duration_s):
    # leave out ACRs from the largest change in fluorescence down, until the change of the
    # ACR-mean fluorescence is no longer positive
    order = np.argsort(-table.f_change.to_numpy())
    curve = []
    for k in range(int((table.f_change > 0).sum()) + 1):
        keep = np.setdiff1d(np.arange(len(table)), order[:k])
        mean_f = np.nanmean(corrected[keep], axis=0)
        curve.append(acr_changes(mean_f[None, :], ctrl, events, max_duration_s)[0])
        if curve[-1] <= 0:
            break
    return order, np.array(curve)


#%% report
def append_log(table, curve, per_acr):
    q1, q3 = table.f_change.quantile([0.25, 0.75])
    rising = table.f_change > 0
    agree = np.sign(table.f_change) == np.sign(table.dff_change)
    up = table.loc[table.stim_up.eq(1)]
    lines = [
        '', f'## 10 December 2026: {SESSION} change per ACR in fluorescence', '',
        f'The entry above leaves the gap between the ACR-mean and the per-ACR strength of '
        f'{SESSION} to its other ACRs or to the per-ACR dF/F step. For each of its {len(table)} '
        f'ACRs I took the stim minus ctrl change with the windows and the {2 * N_DRAWS} ctrl draws '
        f'of the per-ACR strength, once on the corrected fluorescence and once on the saved dF/F, '
        f'whose median reproduces the maps entry ({per_acr:.3g}). In fluorescence, {rising.sum()} '
        f'ACRs rise (median {table.f_change.median():.3g} [{q1:.3g}, {q3:.3g}]); in dF/F '
        f'{(table.dff_change > 0).sum()} do, and the two changes agree in sign in only '
        f'{agree.sum()} ACRs. The rolling 20th percentile of the corrected trace, which '
        f'percentile_dff_cpu divides by (9000 frames, taken here without its edge padding), '
        f'reaches zero or below in {(table.f0_min <= 0).sum()} ACRs (median minimum '
        f'{table.f0_min.median():.3g}), and below zero it reverses the sign of any change in dF/F. '
        f'All {len(up)} stim-Up ACRs rise in both, and their baseline minima '
        f'({up.f0_min.min():.3g} to {up.f0_min.max():.3g}) stay close to zero; where the baseline '
        f'is below zero at the events, the stim Up test on dF/F cannot pass an ACR whose '
        f'fluorescence rises. The change of the fluorescence averaged over the ACRs, the '
        f'ACR-mean strength before dF/F, is {curve[0]:.3g} (mean of the per-ACR changes '
        f'{table.f_change.mean():.3g}); leaving out ACRs from the largest change down, '
        f'{len(curve) - 1} of the {rising.sum()} rising ACRs have to go before it reaches zero '
        f'({curve[-1]:.3g}), so no small set of ACRs carries it. The per-ACR strength of this '
        f'session reverses the sign of a broad rise in fluorescence; the ACR-mean strength keeps '
        f'it, since the baseline of the ACR-mean trace stays above zero (entry above).', '',
        f'Per ACR: outputs/da_hotspots/acr_delta_f_{SESSION.replace("-", "_")}.csv.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    name = SESSION.replace('-', '_')
    output = OUTPUT_ROOT / f'acr_delta_f_{name}.csv'
    if output.exists():
        raise FileExistsError(output)
    row = comparison.final_sessions().set_index('session', drop=False).loc[SESSION]
    table, corrected, ctrl, events = acr_table(row)
    saved = pd.read_csv(OUTPUT_ROOT / 'strength_median_acr.csv').set_index('rec_id').loc[SESSION]
    assert np.isclose(np.nanmedian(table.dff_change), saved.median_acr_strength)
    assert table[['f_change', 'dff_change']].notna().all().all()
    maps = pd.read_csv(OUTPUT_ROOT / f'session_{name}_acrs.csv')
    table = table.merge(maps[['grid_y', 'grid_x', 'median_f', 'stim_up']], how='left',
                        on=['grid_y', 'grid_x'], validate='one_to_one')
    assert table.loc[table.stim_up.eq(1), ['f_change', 'dff_change']].gt(0).all().all()
    order, curve = removal_curve(table, corrected, ctrl, events, row.max_stim_duration_s)
    assert curve[-1] <= 0
    table['removal_order'] = np.argsort(order) + 1
    table['acr_mean_change_without'] = np.nan
    table.loc[order[:len(curve) - 1], 'acr_mean_change_without'] = curve[1:]
    table.to_csv(output, index=False)
    append_log(table, curve, saved.median_acr_strength)


if __name__ == '__main__':
    main()
