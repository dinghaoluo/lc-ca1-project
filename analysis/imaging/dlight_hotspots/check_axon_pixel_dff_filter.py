'''
Created on Fri Dec 11 2026

recompute the axon-pixel strength with the 5 SD step of percentile_dff_cpu, which the first pass
left out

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
from analyse_amplitude_up_other_change import LABELS
from analyse_axon_pixel_strength import OUTCOMES, PIXEL_SETS, responses
from analyse_ctrl_window_matched import response_start
from analyse_stim_sessions_valid_acrs import rank_text, spread
from up_fraction_ctrl_stim import SESSION_ROOT

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT


#%% strength with the step, from the saved pooled traces
output = OUTPUT_ROOT / 'axon_pixel_strength_with_5sd.csv'
assert not output.exists()
table = pd.read_csv(OUTPUT_ROOT / 'axon_pixel_strength.csv')
sessions = comparison.final_sessions().set_index('session', drop=False)

for name, _ in PIXEL_SETS:
    table[f'{name}_stim_minus_ctrl_5sd'] = np.nan
for i, row in table.iterrows():
    folder = SESSION_ROOT / row.rec_id
    corrected = np.load(folder / 'axon_pixel_regression' / 'corrected_dlight_trace.npy')[0]
    ctrl_frames = comparison.ctrl_onsets(pd.read_parquet(folder / f'{row.rec_id}_per_acr_trial.parquet'))
    events = comparison.load_events(row.rec_id)
    start = response_start(sessions.loc[row.rec_id])
    # rows of the saved array are the pixel sets the session has, in the order of PIXEL_SETS
    present = [name for name, _ in PIXEL_SETS if pd.notna(row[f'{name}_valid'])]
    assert len(present) == corrected.shape[0]
    for j, name in enumerate(present):
        # one row per call, so the limit comes from the trace itself as it would for a pooled trace
        ctrl, stim = responses(comparison.percentile_dff_cpu(corrected[j:j + 1]), ctrl_frames, events, start)
        table.loc[i, f'{name}_stim_minus_ctrl_5sd'] = (stim - ctrl)[0]
    print(row.rec_id, flush=True)
table.to_csv(output, index=False)


#%% log
lines = [
    '', '## 11 December 2026: axon-pixel strength with the 5 SD step', '',
    'The reason given above for leaving out the 5 SD step of percentile_dff_cpu (that on one pooled '
    'trace it would blank the stimulation response) came from reading trace_filter and was not '
    'measured. Applied to the saved pooled traces, one row per pixel set so that the limit comes from '
    'the trace itself:', '',
]
for name, label in PIXEL_SETS:
    plain, stepped = table[f'{name}_stim_minus_ctrl'], table[f'{name}_stim_minus_ctrl_5sd']
    change = stepped - plain
    worst = change.abs().idxmax()
    lines.append(f'{label}: strength {spread(stepped)} with the step against {spread(plain)} without, '
                 f'change per session {spread(change)}, largest {change[worst]:.3g} in {table.rec_id[worst]}, '
                 f'n={stepped.count()}.')
    for outcome in OUTCOMES:
        lines.append(f'  against {LABELS[outcome][0].lower()}{LABELS[outcome][1:]}: with the step '
                     f'{rank_text(table, f"{name}_stim_minus_ctrl_5sd", outcome)}; without '
                     f'{rank_text(table, f"{name}_stim_minus_ctrl", outcome)}.')
lines += ['', 'Per session: outputs/da_hotspots/axon_pixel_strength_with_5sd.csv.', '']
with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
    stream.write('\n'.join(lines))
print('\n'.join(lines))
