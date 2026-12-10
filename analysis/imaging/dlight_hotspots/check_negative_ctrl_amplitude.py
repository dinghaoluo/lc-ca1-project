'''
Created on Thu Dec 10 2026

list the sessions with a negative held-out ctrl-Up median in panel_lc_stim_v3 and look at the
ctrl-Up ACRs of A136i-20250731-01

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

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
SESSION     = 'A136i-20250731-01'


#%% tables
def robust_z(values, reference):
    deviation = np.abs(reference - np.median(reference))
    return (values - np.median(reference)) / (1.4826 * np.median(deviation))


def negative_sessions():
    panel = pd.read_csv(OUTPUT_ROOT / 'amplitude_ctrl_stim_dlight_up.csv')
    panel = panel.loc[panel.channel.eq('dlight') & ~panel.rec_id.isin(comparison.EXCLUDED_SESSIONS)]
    return panel.dropna(subset=['median_ctrl']), panel.loc[panel.median_ctrl < 0] \
        .sort_values('median_ctrl')


def ctrl_up_acrs():
    acrs = pd.read_csv(OUTPUT_ROOT / 'held_out_acr_amplitudes.csv')
    session = acrs.loc[acrs.rec_id.eq(SESSION)]
    up = session.dropna(subset=['ctrl_up', 'stim']).copy()
    # against every ACR of the session, the ctrl amplitude being the mean of the two halves
    up['ctrl_z'] = robust_z(up.ctrl_up, session.ctrl_all.dropna().to_numpy())
    up['stim_z'] = robust_z(up.stim, session.stim.dropna().to_numpy())
    up['called_in'] = np.where(up.up_half_1 & up.up_half_2, 'both halves',
                               np.where(up.up_half_1, 'half 1', 'half 2'))
    return up, session


#%% report
def append_log(panel, negative, up, session):
    listed = '; '.join(f'{row.rec_id} {row.median_ctrl:.3g} ({row.n_paired_acr} ACRs)'
                       for row in negative.itertuples())
    acrs = '; '.join(
        f'({row.grid_y}, {row.grid_x}), Up in {row.called_in}: median F {row.median_f:.3g}, ctrl '
        f'{row.ctrl_up:.3g} (z {row.ctrl_z:.3g}), stim {row.stim:.3g} (z {row.stim_z:.3g})'
        for row in up.itertuples())
    lines = [
        '', '## 10 December 2026: negative ctrl amplitudes in panel v3', '',
        f'{comparison.EXCLUSION_NOTE} The ctrl value of the amplitude panel of panel_lc_stim_v3.png '
        f'is the median held-out ctrl amplitude of the ctrl-Up ACRs (amplitude_ctrl_stim_dlight_up.csv). '
        f'It is negative in {len(negative)} of {len(panel)} sessions (session, median ctrl, held-out '
        f'ctrl-Up ACRs): {listed}.', '',
        f'{SESSION} has {len(session)} ACRs with a median corrected fluorescence of '
        f'{session.median_f.median():.3g} (range {session.median_f.min():.3g} to '
        f'{session.median_f.max():.3g}). Its ctrl-Up ACRs, as (grid y, grid x), with the ctrl '
        f'amplitude held out from the half that called them, the stim amplitude over all events, '
        f'and each robust z (1.4826 x MAD) against all ACRs of the session, the ctrl reference '
        f'being the mean of the two halves: {acrs}.', '',
        f'Per ACR: outputs/da_hotspots/ctrl_up_acrs_{SESSION.replace("-", "_")}.csv.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / f'ctrl_up_acrs_{SESSION.replace("-", "_")}.csv'
    if output.exists():
        raise FileExistsError(output)
    panel, negative = negative_sessions()
    up, session = ctrl_up_acrs()
    up.to_csv(output, index=False)
    append_log(panel, negative, up, session)


if __name__ == '__main__':
    main()
