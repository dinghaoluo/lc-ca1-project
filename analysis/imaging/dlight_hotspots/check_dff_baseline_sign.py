'''
Created on Thu Dec 10 2026

check in every stim session whether the baseline that percentile_dff_cpu divides by sits at or below
zero at the event onsets, and whether the per-ACR stim minus ctrl change then has opposite signs in
corrected fluorescence and in dF/F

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
from plot_largest_strength_session import acr_changes, session_inputs
from up_fraction_ctrl_stim import N_DRAWS, SESSION_ROOT

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
GROUPS      = ('above zero at both onsets', 'at or below zero at both', 'mixed')


#%% per ACR
def session_acrs(row):
    coords, ctrl, events, dff = session_inputs(row)
    corrected = np.load(SESSION_ROOT / row.session / 'single_trial_regression'
                        / 'corrected_dlight_trace.npy', mmap_mode='r')
    corrected = np.asarray(corrected.reshape(comparison.GRID_N ** 2, -1)
                           [coords[:, 0] * comparison.GRID_N + coords[:, 1]], dtype=float)
    # the 9000-frame baseline varies slowly, so its value at an onset holds across the windows
    baseline = comparison.percentile_baseline(corrected)
    stim_frames = events.onset_frame.to_numpy(dtype=int)
    ctrl_frames = ctrl.onset_frame.drop_duplicates().to_numpy(dtype=int)
    return pd.DataFrame(dict(
        rec_id=row.session, animal=row.animal, grid_y=coords[:, 0], grid_x=coords[:, 1],
        median_f=np.nanmedian(corrected, axis=1),
        f0_stim=np.median(baseline[:, stim_frames], axis=1),
        f0_ctrl=np.median(baseline[:, ctrl_frames], axis=1),
        f_change=acr_changes(corrected, ctrl, events, row.max_stim_duration_s),
        dff_change=acr_changes(dff, ctrl, events, row.max_stim_duration_s)))


def baseline_group(acrs):
    return np.select([(acrs.f0_stim > 0) & (acrs.f0_ctrl > 0),
                      (acrs.f0_stim <= 0) & (acrs.f0_ctrl <= 0)], GROUPS[:2], GROUPS[2])


#%% per session
def session_summary(acrs):
    rows = []
    for (rec_id, animal), session in acrs.groupby(['rec_id', 'animal'], sort=False):
        finite = session.dropna(subset=['f_change', 'dff_change'])
        rows.append(dict(
            rec_id=rec_id, animal=animal, n_acr=len(session), n_finite=len(finite),
            median_f=session.median_f.median(),
            pct_f0_stim_nonpositive=100 * (session.f0_stim <= 0).mean(),
            pct_f0_ctrl_nonpositive=100 * (session.f0_ctrl <= 0).mean(),
            pct_sign_disagree=100 * (np.sign(finite.f_change) != np.sign(finite.dff_change)).mean(),
            median_f_change=finite.f_change.median(), median_dff_change=finite.dff_change.median()))
    return pd.DataFrame(rows)


#%% report
def iqr_text(values, digits='.3g'):
    q1, q3 = values.quantile([0.25, 0.75])
    return (f'{values.median():{digits}} [{q1:{digits}}, {q3:{digits}}], range '
            f'{values.min():{digits}} to {values.max():{digits}}')


def append_log(acrs, sessions):
    finite = acrs.dropna(subset=['f_change', 'dff_change'])
    disagree = pd.Series(np.sign(finite.f_change) != np.sign(finite.dff_change), index=finite.index)
    pooled = disagree.groupby(baseline_group(finite)).agg(['size', 'mean'])
    pooled_text = '; '.join(f'{group}, {pooled.loc[group, "size"]} ACRs, '
                            f'{100 * pooled.loc[group, "mean"]:.3g}% disagree'
                            for group in GROUPS if group in pooled.index)
    by_animal = sessions.groupby('animal').pct_f0_stim_nonpositive.median()
    animal_text = ', '.join(f'{animal} {value:.3g}' for animal, value in by_animal.items())
    worst = sessions.sort_values('pct_f0_stim_nonpositive', ascending=False).head(5)
    worst_text = '; '.join(f'{s.rec_id} {s.pct_f0_stim_nonpositive:.3g}, '
                           f'{s.pct_sign_disagree:.3g}, {s.median_f:.3g}' for s in worst.itertuples())
    lines = [
        '', '## 10 December 2026: sign of the dF/F baseline in the stim sessions', '',
        f'{comparison.EXCLUSION_NOTE} That exclusion (8 December) rests on the rolling baseline of '
        f'the ACR-mean trace; the per-ACR baselines, which the per-ACR dF/F behind the Up calls '
        f'and amplitudes divides by, were not checked, and in A146i-20250911-01 most of them reach '
        f'zero or below while its ACR-mean baseline stays above 0.25 (entries above). The saved '
        f'per-ACR dF/F is percentile_dff_cpu of the '
        f'corrected trace over the valid grid cells (rebuilt bit for bit for A146i-20250911-01, '
        f'whose 215 valid cells are its ACRs), so the baseline it divides by can be taken exactly; '
        f'I moved that rolling 20th percentile (9000 frames, reflect padding) into '
        f'percentile_baseline, which leaves the output of percentile_dff_cpu unchanged on that '
        f'session. Per ACR I took the baseline at each onset, its median over the stim events and '
        f'over the unique ctrl run onsets, and, as in the entry above, the stim minus ctrl change '
        f'with the windows and the {2 * N_DRAWS} ctrl draws of the per-ACR strength, in corrected '
        f'fluorescence and in dF/F; the dF/F medians reproduce the saved per-ACR strength of all '
        f'{len(sessions)} sessions.', '',
        f'Across the {len(sessions)} sessions ({sessions.animal.nunique()} animals), the % of ACRs '
        f'whose baseline is at or below zero at the stim onsets is '
        f'{iqr_text(sessions.pct_f0_stim_nonpositive)}, and at the ctrl onsets '
        f'{iqr_text(sessions.pct_f0_ctrl_nonpositive)}; '
        f'{(sessions.pct_f0_stim_nonpositive > 0).sum()} sessions have at least one such ACR at '
        f'the stim onsets and {(sessions.pct_f0_stim_nonpositive > 50).sum()} have more than '
        f'half. Median per animal at the stim onsets: {animal_text}. The % of ACRs whose two '
        f'changes disagree in sign is {iqr_text(sessions.pct_sign_disagree)}. Pooled over the '
        f'{len(finite)} ACRs: {pooled_text}. Sessions with the most ACRs at or below zero at the '
        f'stim onsets (% at the stim onsets, % disagreeing, median corrected fluorescence): '
        f'{worst_text}.', '',
        'Per session: outputs/da_hotspots/dff_baseline_sign.csv; per ACR: '
        'outputs/da_hotspots/dff_baseline_sign_per_acr.csv.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'dff_baseline_sign.csv'
    per_acr_output = OUTPUT_ROOT / 'dff_baseline_sign_per_acr.csv'
    for path in (output, per_acr_output):
        if path.exists():
            raise FileExistsError(path)
    saved = pd.read_csv(OUTPUT_ROOT / 'strength_median_acr.csv').set_index('rec_id')
    acrs = []
    for row in comparison.final_sessions().itertuples():
        table = session_acrs(row)
        assert np.isclose(table.dff_change.median(), saved.median_acr_strength[row.session])
        acrs.append(table)
        print(row.session, flush=True)
    acrs = pd.concat(acrs, ignore_index=True)
    sessions = session_summary(acrs)
    acrs.to_csv(per_acr_output, index=False)
    sessions.to_csv(output, index=False)
    append_log(acrs, sessions)


if __name__ == '__main__':
    main()
