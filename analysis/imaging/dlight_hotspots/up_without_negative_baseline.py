'''
Created on Thu Dec 10 2026

recompute the dLight % Up and both panels of panel_lc_stim_v3 in the stim sessions with the ACRs
whose dF/F baseline is at or below zero at any ctrl or stim onset left out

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
from analyse_amplitude_up_other_change import session_changes
from plot_largest_strength_session import session_inputs, session_maps
from plot_panel_lc_stim_v3 import load_panels, make_figure
from up_fraction_ctrl_stim import SESSION_ROOT

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
PANELS      = (('dLight % Up ACRs', 'ctrl_up_pct', 'stim_up_pct'),
               ('dLight response amplitude', 'median_ctrl', 'median_stim'))


#%% per ACR
def session_acrs(row, saved):
    # the per-ACR Up calls of up_fraction_ctrl_stim.py; session_maps checks them against the saved % Up
    acrs = session_maps(row, saved)
    _, ctrl, events, _ = session_inputs(row)
    corrected = np.load(SESSION_ROOT / row.session / 'single_trial_regression'
                        / 'corrected_dlight_trace.npy', mmap_mode='r')
    grids = acrs.grid_y.to_numpy() * comparison.GRID_N + acrs.grid_x.to_numpy()
    corrected = np.asarray(corrected.reshape(comparison.GRID_N ** 2, -1)[grids], dtype=float)
    onsets = np.concatenate([ctrl.onset_frame.to_numpy(dtype=int),
                             events.onset_frame.to_numpy(dtype=int)])
    acrs['min_f0'] = comparison.percentile_baseline(corrected)[:, onsets].min(axis=1)
    acrs.insert(0, 'rec_id', row.session)
    acrs.insert(1, 'animal', row.animal)
    return acrs


#%% per session
def amplitude_medians(held):
    if held.empty:
        return 0, np.nan, np.nan
    changes = session_changes(held)
    return changes['up_n_acr'], changes['up_median_ctrl'], changes['up_median_stim']


def session_row(acrs, held):
    flags = acrs[['grid_y', 'grid_x']].assign(flagged=acrs.min_f0 <= 0)
    held = held.merge(flags, how='left', on=['grid_y', 'grid_x'], validate='one_to_one')
    assert held.flagged.notna().all() and len(held) == len(acrs)
    kept = acrs.loc[~flags.flagged]
    row = dict(rec_id=acrs.rec_id.iloc[0], animal=acrs.animal.iloc[0], n_acr=len(acrs),
               n_flagged=int(flags.flagged.sum()))
    for suffix, subset, subset_held in (('', acrs, held),
                                        ('_without', kept, held.loc[~held.flagged.astype(bool)])):
        row[f'ctrl_up_pct{suffix}'] = 100 * subset.ctrl_up.mean() if len(subset) else np.nan
        row[f'stim_up_pct{suffix}'] = 100 * subset.stim_up.mean() if len(subset) else np.nan
        (row[f'n_ctrl_up_acr{suffix}'], row[f'median_ctrl{suffix}'],
         row[f'median_stim{suffix}']) = amplitude_medians(subset_held)
    return row


def without_panels(table):
    panels = []
    for label, ctrl, stim in PANELS:
        panel = table[['rec_id', 'animal', f'{ctrl}_without', f'{stim}_without']]
        panel = panel.rename(columns={f'{ctrl}_without': 'ctrl', f'{stim}_without': 'stim'})
        panels.append((label, panel.dropna()))
    return tuple(panels)


#%% report
def iqr_text(values):
    q1, q3 = values.quantile([0.25, 0.75])
    return f'{values.median():.3g} [{q1:.3g}, {q3:.3g}]'


def panel_text(panel):
    test = wilcoxon(panel.ctrl, panel.stim)
    return (f'ctrl median {panel.ctrl.median():.3g}, stim median {panel.stim.median():.3g}, '
            f'Wilcoxon W={test.statistic:.6g}, p={test.pvalue:.3g}, n={len(panel)} sessions')


def append_log(before, after, table):
    lost = table.loc[table.n_flagged.eq(table.n_acr), 'rec_id']
    lines = [
        '', '## 10 December 2026: dLight % Up and panel v3 without ACRs whose baseline reaches zero',
        '',
        f'{comparison.EXCLUSION_NOTE} In each stim session I left out the ACRs whose dF/F baseline '
        f'(percentile_baseline of the corrected trace, the exact denominator of the saved per-ACR '
        f'dF/F) is at or below zero at any ctrl run onset or stim onset: {table.n_flagged.sum()} '
        f'of {table.n_acr.sum()} ACRs, per session {iqr_text(100 * table.n_flagged / table.n_acr)}% '
        f'(range {(100 * table.n_flagged / table.n_acr).min():.3g} to '
        f'{(100 * table.n_flagged / table.n_acr).max():.3g}), and every ACR of '
        f'{len(lost)} sessions{" (" + ", ".join(lost) + ")" if len(lost) else ""}. The per-ACR Up '
        f'calls are those of up_fraction_ctrl_stim.py (the 20 equal-number ctrl draws and the stim '
        f'test), rebuilt with session_maps, which reproduces the saved ctrl and stim % Up of every '
        f'session; the amplitude panel uses the held-out ctrl-Up amplitudes of '
        f'held_out_acr_amplitudes.csv, which reproduce amplitude_ctrl_stim_dlight_up.csv. Leaving '
        f'an ACR out does not change the call of another, since each is tested against its own '
        f'shuffle.', '',
        f'% Up, change per session (without minus with): ctrl '
        f'{iqr_text(table.ctrl_up_pct_without - table.ctrl_up_pct)}, stim '
        f'{iqr_text(table.stim_up_pct_without - table.stim_up_pct)} points.',
    ]
    for (label, panel_before), (_, panel_after) in zip(before, after):
        lines.append(f'{label}, all ACRs: {panel_text(panel_before)}; without the flagged ACRs: '
                     f'{panel_text(panel_after)}.')
    lines += ['', 'Figure: figures/dlight_hotspots/panel_lc_stim_v3_without_negative_baseline.png.',
              'Per session: outputs/da_hotspots/up_without_negative_baseline.csv; per ACR: '
              'outputs/da_hotspots/up_without_negative_baseline_per_acr.csv.', '']
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'up_without_negative_baseline.csv'
    per_acr_output = OUTPUT_ROOT / 'up_without_negative_baseline_per_acr.csv'
    figure = FIGURE_ROOT / 'panel_lc_stim_v3_without_negative_baseline.png'
    for path in (output, per_acr_output, figure):
        if path.exists():
            raise FileExistsError(path)
    saved = pd.read_csv(OUTPUT_ROOT / 'up_fraction_ctrl_stim.csv').set_index('rec_id')
    held = pd.read_csv(OUTPUT_ROOT / 'held_out_acr_amplitudes.csv')
    rows, tables = [], []
    for row in comparison.final_sessions().itertuples():
        acrs = session_acrs(row, saved.loc[row.session])
        rows.append(session_row(acrs, held.loc[held.rec_id.eq(row.session)]))
        tables.append(acrs)
        print(row.session, flush=True)
    table = pd.DataFrame(rows)
    before = load_panels()
    # with every ACR the two panels are those of plot_panel_lc_stim_v3.py
    for (_, panel), (_, ctrl, stim) in zip(before, PANELS):
        check = table.set_index('rec_id').loc[panel.rec_id]
        assert np.allclose(check[ctrl], panel.ctrl) and np.allclose(check[stim], panel.stim)
    after = without_panels(table)
    make_figure(after, figure)
    pd.concat(tables, ignore_index=True).to_csv(per_acr_output, index=False)
    table.to_csv(output, index=False)
    append_log(before, after, table)


if __name__ == '__main__':
    main()
