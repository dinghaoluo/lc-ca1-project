'''
Created on Thu Dec 10 2026

follow up the two baseline checks: why no endogenous ACR is flagged, and whether leaving the flagged
stim ACRs out only selects the brighter ones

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
from scipy.stats import wilcoxon

import compare_ctrl_stim_dlight as comparison
from validate_grid_response_test import RAW_ROOT, event_frames, load_behaviour, profile_path, recnames

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
# thresh_baseline_dlight of Jingyu's dlight_imaging/Dbh_dlight/population_profile_dataframe_pool.py
FLOOR       = 2
MIN_KEPT    = 10


#%% the floor of the endogenous profiles
def floor_row(recname):
    profile = pd.read_parquet(profile_path(recname),
                              columns=['roi_id', 'edge', 'red_valid', 'dlight_valid',
                                       'baseline_dlight_min'])
    candidates = profile.loc[~profile.edge.astype(bool) & profile.red_valid.astype(bool)]
    below = candidates.baseline_dlight_min <= FLOOR
    coords = np.asarray(candidates.loc[below, 'roi_id'].tolist(), dtype=int).reshape(-1, 2)
    onsets = event_frames(load_behaviour(RAW_ROOT / 'behaviour_profile' / f'{recname}.pkl'))[0]
    baseline = np.load(RAW_ROOT / 'regression_res_grid_free_dilation' / recname
                       / 'single_trial_regression' / 'dilation_k=0' / 'baseline_corrected_dlight.npy',
                       mmap_mode='r')
    at_onsets = np.asarray(baseline[coords[:, 0], coords[:, 1], :])[:, onsets]
    return dict(rec_id=recname, animal=recname.split('-')[0], n_candidates=len(candidates),
                n_below_floor=int(below.sum()),
                n_below_floor_valid=int((below & candidates.dlight_valid.astype(bool)).sum()),
                n_nonpositive=int((candidates.baseline_dlight_min <= 0).sum()),
                n_nonpositive_at_onset=int((at_onsets <= 0).any(axis=1).sum()))


#%% what the flagged stim ACRs do
def stim_acrs():
    acrs = pd.read_csv(OUTPUT_ROOT / 'up_without_negative_baseline_per_acr.csv')
    changes = pd.read_csv(OUTPUT_ROOT / 'dff_baseline_sign_per_acr.csv')[
        ['rec_id', 'grid_y', 'grid_x', 'f_change', 'f0_stim', 'f0_ctrl']]
    acrs = acrs.merge(changes, on=['rec_id', 'grid_y', 'grid_x'], validate='one_to_one')
    acrs['flagged'] = acrs.min_f0 <= 0
    return acrs


def brightness_split(acrs):
    rows = []
    for rec_id, session in acrs.loc[~acrs.flagged].groupby('rec_id', sort=False):
        if len(session) < MIN_KEPT:
            continue
        bright = session.median_f > session.median_f.median()
        rows.append(dict(rec_id=rec_id, dim=100 * session.loc[~bright, 'stim_up'].mean(),
                         bright=100 * session.loc[bright, 'stim_up'].mean()))
    return pd.DataFrame(rows)


#%% report
def append_log(floor, acrs, split, sessions, red, endogenous_min):
    share = 100 * floor.n_below_floor / floor.n_candidates
    q1, q3 = share.quantile([0.25, 0.75])
    above = (acrs.f0_stim > FLOOR) & (acrs.f0_ctrl > FLOOR)
    per_session = above.groupby(acrs.rec_id).sum()
    kept = sessions.n_acr - sessions.n_flagged
    flagged, unflagged = acrs.loc[acrs.flagged], acrs.loc[~acrs.flagged]
    amplitude_lost = sessions.loc[sessions.median_ctrl_without.isna()
                                  & sessions.median_ctrl.notna()]
    lost_text = ', '.join(f'{row.rec_id} ({row.n_flagged} of {row.n_acr} ACRs flagged)'
                          for row in amplitude_lost.itertuples())
    dim_above_all = int((split.dim.to_numpy()
                         > sessions.set_index('rec_id').loc[split.rec_id, 'stim_up_pct'].to_numpy()).sum())
    test = wilcoxon(red.red_ctrl_up_pct, red.red_stim_up_pct)
    lines = [
        '', '## 10 December 2026: what the two baseline checks rest on', '',
        f'The endogenous check above flags no ACR, and its lowest baseline sits just above {FLOOR}. '
        f'The reason is in the profiles it reads: dlight_valid requires the whole-session minimum of '
        f'the saved baseline to exceed {FLOOR} (thresh_baseline_dlight in Jingyu\'s '
        f'dlight_imaging/Dbh_dlight/population_profile_dataframe_pool.py), so the saved Up test never '
        f'saw an ACR with a baseline near zero. Over the {len(floor)} recordings the floor removes '
        f'{floor.n_below_floor.sum()} of {floor.n_candidates.sum()} non-edge ACRs with a valid red '
        f'channel ({100 * floor.n_below_floor.sum() / floor.n_candidates.sum():.3g}%; per recording '
        f'{share.median():.3g} [{q1:.3g}, {q3:.3g}]%), and none of them is dlight_valid. Only '
        f'{floor.n_nonpositive.sum()} of the {floor.n_candidates.sum()} have a baseline at or below '
        f'zero at any frame ({floor.n_nonpositive_at_onset.sum()} of them at a run onset). The stim '
        f'sessions have no such floor and are much dimmer: their per-ACR median baseline over the '
        f'stim onsets has a median of {acrs.f0_stim.median():.3g} (the lowest baseline of an '
        f'endogenous ACR over its onsets has a median of {endogenous_min:.3g}), only {above.sum()} '
        f'of {len(acrs)} ACRs '
        f'({100 * above.mean():.3g}%) have a median baseline above {FLOOR} at both the stim and the '
        f'ctrl onsets, {(per_session == 0).sum()} sessions would keep no ACR and '
        f'{(per_session < MIN_KEPT).sum()} of {len(per_session)} fewer than {MIN_KEPT}. The '
        f'endogenous floor cannot be applied to the stim sessions as it is.', '',
        f'The stim % Up rise without the flagged ACRs is large, so I checked it after seeing it. The '
        f'kept ACRs per session have a median of {kept.median():.3g} (range {kept.min()} to '
        f'{kept.max()}; {(kept < 20).sum()} sessions keep fewer than 20), and '
        f'{len(amplitude_lost)} sessions lose their amplitude for want of a ctrl-Up ACR: '
        f'{lost_text}. The flagged ACRs mostly rise in corrected fluorescence, '
        f'{100 * (flagged.f_change > 0).mean():.3g}% of {len(flagged)} (kept: '
        f'{100 * (unflagged.f_change > 0).mean():.3g}% of {len(unflagged)}), but only '
        f'{100 * flagged.stim_up.mean():.3g}% of them are called stim Up, against '
        f'{100 * unflagged.stim_up.mean():.3g}% of the kept ACRs, as the reversed sign predicts. '
        f'Leaving them out could still just select bright ACRs, so within the kept ACRs of each '
        f'session with at least {MIN_KEPT} of them I split at the median corrected fluorescence: '
        f'stim Up is {split.dim.median():.3g}% in the dimmer half and {split.bright.median():.3g}% '
        f'in the brighter half (medians over {len(split)} sessions), and the dimmer half is above '
        f'the all-ACR % Up of its session in {dim_above_all} of {len(split)}. % Up does not climb '
        f'with brightness among the kept ACRs, which argues against brightness selection; what the '
        f'flagged ACRs would score with a dF/F of the right sign is unknown, so the % Up without '
        f'them describes only the ACRs that can be scored. The saved red channel, on all ACRs, also '
        f'rises with stimulation (% Up median {red.red_ctrl_up_pct.median():.3g} to '
        f'{red.red_stim_up_pct.median():.3g}, higher in '
        f'{(red.red_stim_up_pct > red.red_ctrl_up_pct).sum()} of {len(red)} sessions, Wilcoxon '
        f'p={test.pvalue:.3g}), by much less than dLight; red with the flagged ACRs left out has '
        f'not been run.', '',
        'Per recording: outputs/da_hotspots/endogenous_baseline_floor.csv.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'endogenous_baseline_floor.csv'
    if output.exists():
        raise FileExistsError(output)
    floor = pd.DataFrame([floor_row(recname) for recname in recnames])
    assert floor.n_below_floor_valid.sum() == 0
    acrs = stim_acrs()
    sessions = pd.read_csv(OUTPUT_ROOT / 'up_without_negative_baseline.csv')
    red = pd.read_csv(OUTPUT_ROOT / 'up_fraction_ctrl_stim.csv')
    red = red.loc[~red.rec_id.isin(comparison.EXCLUDED_SESSIONS)]
    endogenous = pd.read_csv(OUTPUT_ROOT / 'dff_baseline_sign_endogenous_per_acr.csv')
    floor.to_csv(output, index=False)
    append_log(floor, acrs, brightness_split(acrs), sessions, red, endogenous.min_f0.median())


if __name__ == '__main__':
    main()
