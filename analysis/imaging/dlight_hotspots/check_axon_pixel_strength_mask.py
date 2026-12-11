'''
Created on Fri Dec 11 2026

compare the all-pixel axon strength with the Figure 3D mask on the sessions that have the mask,
and ask whether the fraction of responding axon ROIs carries the relation with % Up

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

import pandas as pd

from analyse_amplitude_up_other_change import LABELS
from analyse_stim_sessions_valid_acrs import rank_text, spread

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
OUTCOMES    = ('up_pct_change', 'up_median_change', 'other_median_change')


#%% load
table = pd.read_csv(OUTPUT_ROOT / 'axon_pixel_strength.csv')
table['responding_fraction'] = table.n_responding_roi / table.n_axon_roi
masked = table.dropna(subset=['fig3d_stim_minus_ctrl']).copy()
left_out = table.loc[table.fig3d_stim_minus_ctrl.isna()]
masked['strength_gap'] = (masked.fig3d_stim_minus_ctrl - masked.all_stim_minus_ctrl).abs()


#%% log
def relations(x):
    return '; '.join(f'{LABELS[outcome][0].lower()}{LABELS[outcome][1:]} {rank_text(masked, x, outcome)}'
                     for outcome in OUTCOMES)


def session_text(row):
    return (f'{row.rec_id} has {row.n_responding_roi} of {row.n_axon_roi} ROIs responding and keeps '
            f'{row.fig3d_n_pixels:.0f} of {row.all_n_pixels:.0f} pixels, strength '
            f'{row.all_stim_minus_ctrl:.3f} over all pixels and {row.fig3d_stim_minus_ctrl:.3f} in the mask')


lines = [
    '', '## 11 December 2026: axon-pixel strength, all pixels against the Figure 3D mask', '',
    'Looked at after the first result, which showed a relation with the strength over all axon '
    'pixels and none with the Figure 3D mask. Six sessions have no Figure 3D mask: '
    f'{", ".join(left_out.rec_id)}. One has no responding ROI (A152i-20251113-03, 0 of 2) and the '
    'other five lose more than half of their responding-ROI pixels to the dLight mask, which the '
    f'figure script skips. They are the weak sessions: strength over all pixels {spread(left_out.all_stim_minus_ctrl)} '
    f'against {spread(masked.all_stim_minus_ctrl)} in the other {len(masked)}, % Up change '
    f'{spread(left_out.up_pct_change)} against {spread(masked.up_pct_change)}.',
    '',
    f'On the {len(masked)} sessions with the mask, all axon pixels against: {relations("all_stim_minus_ctrl")}. '
    f'Figure 3D mask against: {relations("fig3d_stim_minus_ctrl")}. The two strengths against each other: '
    f'{rank_text(masked, "all_stim_minus_ctrl", "fig3d_stim_minus_ctrl")}.',
    '',
    'The two strengths differ most where few ROIs respond. '
    + '; '.join(session_text(row) for _, row in masked.nlargest(2, 'strength_gap').iterrows()) + '. '
    f'Across the {len(masked)} sessions the gap between the two strengths against the fraction of '
    f'responding ROIs: {rank_text(masked, "strength_gap", "responding_fraction")}.',
    '',
    'The fraction of responding ROIs (all 34 sessions) against % Up change: '
    f'{rank_text(table, "responding_fraction", "up_pct_change")}; against the strength over all '
    f'pixels: {rank_text(table, "responding_fraction", "all_stim_minus_ctrl")}. The mean over all '
    'pixels carries how much of the axon area responds as well as how strongly, the mean over '
    'the responding ROIs only the second. To separate the selection of ROIs from the adaptive '
    'dLight mask, extract the responding ROIs with the enhanced dLight mask and all ROIs with the '
    'adaptive mask (two more passes over the movies); not done.', '',
]
with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
    stream.write('\n'.join(lines))
print('\n'.join(lines))
