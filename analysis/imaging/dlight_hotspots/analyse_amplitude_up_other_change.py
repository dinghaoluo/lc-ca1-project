'''
Created on Thu Dec 10 2026

split the held-out stim minus ctrl dLight amplitude change between ctrl-Up and ctrl-Other ACRs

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

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

import compare_ctrl_stim_dlight as comparison
from amplitude_ctrl_stim import stim_amplitude
from analyse_axon_response_vs_up import EXACT_P_NOTE, spearman_test
from grid_response_test import classify_up, quantify_grid_response
from plot_panel_mean_shift_v2 import star_code
from up_fraction_ctrl_stim import N_DRAWS, N_SHUFFLE, SEED, SESSION_ROOT, window_mean

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
CHANGES     = (('up_median_change', 'Ctrl-Up, median stim minus median ctrl'),
               ('other_median_change', 'Ctrl-Other, median stim minus median ctrl'),
               ('up_acr_change', 'Ctrl-Up, median of ACR stim minus ctrl'),
               ('other_acr_change', 'Ctrl-Other, median of ACR stim minus ctrl'),
               ('all_acr_change', 'All ACRs, median of ACR stim minus ctrl'))
LABELS      = dict(CHANGES, up_pct_change='Stim minus ctrl % Up ACRs',
                   strength='Stim minus ctrl ACR-mean response')
# first row the difference of medians, second the median of ACR differences
RELATIONS   = (('up_median_change', 'other_median_change'),
               ('other_median_change', 'up_pct_change'),
               ('all_acr_change', 'up_pct_change'),
               ('up_acr_change', 'other_acr_change'),
               ('other_acr_change', 'up_pct_change'),
               ('all_acr_change', 'strength'))


#%% held-out ctrl amplitudes, as in plot_panel_lc_stim_v2.py session_summary
def held_out_acrs(row):
    recname = row.session
    folder = SESSION_ROOT / recname
    labels = pd.read_parquet(folder / f'{recname}_per_acr_trial.parquet')
    coords = labels[['grid_y', 'grid_x']].drop_duplicates().to_numpy(int)
    grids = coords[:, 0] * comparison.GRID_N + coords[:, 1]
    ctrl = labels.loc[labels.condition.eq('ctrl'), 'onset_frame'].drop_duplicates().to_numpy(int)
    events = comparison.load_events(recname)
    stim_frames = events.onset_frame.to_numpy(int)
    start = 60 + int(round(row.max_stim_duration_s * comparison.SAMP_FREQ)) + 1
    rng = np.random.RandomState(SEED)
    halves = np.array_split(rng.permutation(ctrl), 2)
    draws = [np.array([rng.choice(len(half), len(stim_frames), replace=False)
                       for _ in range(N_DRAWS)]) for half in halves]
    regression = folder / 'single_trial_regression'
    dlight = np.load(regression / 'dff_corrected_dlight.npy', mmap_mode='r')
    dlight = dlight.reshape(comparison.GRID_N ** 2, -1)[grids]
    memberships, held = [], []
    for half, selected in zip(halves, draws):
        tested = quantify_grid_response(dlight, half, n_shuffle=N_SHUFFLE, seed=SEED)
        up, _ = classify_up(tested['amplitude'], tested['effect_size'], tested['shuffle_amplitude'],
                            np.zeros(len(grids), bool))
        memberships.append(up)
        held.append(window_mean(window_mean(tested['trial_amplitude'][:, selected])))
    membership = np.column_stack(memberships)
    # the group of one half takes its ctrl amplitude from the other; an ACR Up in one half and
    # Other in the other enters both groups, as in amplitude_ctrl_stim_split.py
    swapped = np.column_stack(held[::-1])
    corrected = np.load(regression / 'corrected_dlight_trace.npy', mmap_mode='r')
    corrected = corrected.reshape(comparison.GRID_N ** 2, -1)[grids]
    return pd.DataFrame(dict(
        rec_id=recname, animal=row.animal, grid_y=coords[:, 0], grid_x=coords[:, 1],
        up_half_1=membership[:, 0], up_half_2=membership[:, 1],
        ctrl_up=window_mean(np.where(membership, swapped, np.nan)),
        ctrl_other=window_mean(np.where(~membership, swapped, np.nan)),
        ctrl_all=window_mean(swapped),
        stim=stim_amplitude(dlight, stim_frames, comparison.build_stim_mask(events, dlight.shape[1]),
                            start),
        median_f=np.nanmedian(corrected, axis=1)))


def session_changes(acrs):
    result = dict(rec_id=acrs.rec_id.iloc[0], animal=acrs.animal.iloc[0])
    for group in ('up', 'other', 'all'):
        paired = acrs.dropna(subset=[f'ctrl_{group}', 'stim'])
        result[f'{group}_n_acr'] = len(paired)
        result[f'{group}_median_ctrl'] = paired[f'ctrl_{group}'].median()
        result[f'{group}_median_stim'] = paired.stim.median()
        result[f'{group}_median_change'] = paired.stim.median() - paired[f'ctrl_{group}'].median()
        result[f'{group}_acr_change'] = (paired.stim - paired[f'ctrl_{group}']).median()
    return result


#%% figure and report
def make_figure(table, path):
    figure, axes = plt.subplots(2, 3, figsize=(10.5, 6.6))
    colours = {animal: f'C{i}' for i, animal in enumerate(sorted(table.animal.unique()))}
    for axis, (x, y) in zip(axes.flat, RELATIONS):
        finite = table.dropna(subset=[x, y])
        for animal, group in finite.groupby('animal'):
            axis.scatter(group[x], group[y], s=18, color=colours[animal], label=animal)
        _, pvalue = spearman_test(finite[x], finite[y])
        axis.text(0.5, 1.03, star_code(pvalue), transform=axis.transAxes, ha='center')
        axis.axvline(0, color='0.5', linestyle='--', linewidth=0.8)
        axis.axhline(0, color='0.5', linestyle='--', linewidth=0.8)
        axis.set_xlabel(LABELS[x], fontsize=8)
        axis.set_ylabel(LABELS[y], fontsize=8)
        axis.spines[['top', 'right']].set_visible(False)
    axes.flat[0].legend(frameon=False, fontsize=8)
    figure.tight_layout()
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)


def append_log(table, matched_split):
    lines = [
        '', '## 10 December 2026: held-out amplitude change in ctrl-Up and ctrl-Other ACRs', '',
        f'{comparison.EXCLUSION_NOTE} The construction is the dLight half of session_summary in '
        f'plot_panel_lc_stim_v2.py: the ctrl trials split in two (RandomState({SEED})), Up called '
        f'on each half, each half\'s Up ACRs given the ctrl amplitude of the other half (mean over '
        f'{N_DRAWS} draws of the stim event count), and the stim amplitude the mean over all stim '
        f'events. The ctrl-Up medians and ACR counts match amplitude_ctrl_stim_dlight_up.csv in '
        f'every session. Ctrl-Other ACRs are the Other ACRs of each half with the amplitude of the '
        f'other half, so an ACR Up in one half and Other in the other enters both groups, as in '
        f'amplitude_ctrl_stim_split.py, whose 18 November ctrl-Up and ctrl-Other medians these '
        f'match in {matched_split} of {len(table)} sessions. For all ACRs the ctrl amplitude is '
        f'the mean of the two halves. Per session and group the change is the median stim minus '
        f'the median ctrl, and also the median over ACRs of each ACR\'s stim minus ctrl; the % Up '
        f'change is from up_fraction_ctrl_stim.csv and the ACR-mean strength from '
        f'strength_vs_spatial.csv. {EXACT_P_NOTE}', '',
    ]
    for column, label in CHANGES:
        values = table[column].dropna()
        low, median, high = np.percentile(values, [25, 50, 75])
        lines.append(f'{label}: median {median:.3g} [{low:.3g}, {high:.3g}], above 0 in '
                     f'{(values > 0).sum()} of {len(values)} sessions.')
    for x, y in RELATIONS:
        finite = table.dropna(subset=[x, y])
        rho, pvalue = spearman_test(finite[x], finite[y])
        lines.append(f'{LABELS[x]} against {LABELS[y][0].lower()}{LABELS[y][1:]}: Spearman '
                     f'rho={rho:.3g}, p={pvalue:.3g}; n={len(finite)} sessions, '
                     f'n={finite.animal.nunique()} animals.')
    lines += ['', 'Figure: figures/dlight_hotspots/amplitude_up_other_change.png.',
              'Per-session results: outputs/da_hotspots/amplitude_up_other_change.csv; per ACR: '
              'outputs/da_hotspots/held_out_acr_amplitudes.csv.', '']
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'amplitude_up_other_change.csv'
    acr_output = OUTPUT_ROOT / 'held_out_acr_amplitudes.csv'
    figure = FIGURE_ROOT / 'amplitude_up_other_change.png'
    for path in (output, acr_output, figure):
        if path.exists():
            raise FileExistsError(path)
    saved = pd.read_csv(OUTPUT_ROOT / 'amplitude_ctrl_stim_dlight_up.csv')
    saved = saved.loc[saved.channel.eq('dlight')].set_index('rec_id')
    split = pd.read_csv(OUTPUT_ROOT / 'amplitude_ctrl_stim_split.csv')
    split = split.loc[split.channel.eq('dlight')].set_index(['rec_id', 'group'])
    fraction = pd.read_csv(OUTPUT_ROOT / 'up_fraction_ctrl_stim.csv').set_index('rec_id')
    strength = pd.read_csv(OUTPUT_ROOT / 'strength_vs_spatial.csv').set_index('rec_id')
    rows, acrs, matched_split = [], [], 0
    for _, row in comparison.final_sessions().iterrows():
        session = held_out_acrs(row)
        result = session_changes(session)
        reference = saved.loc[row.session]
        assert result['up_n_acr'] == reference.n_paired_acr
        assert np.allclose([result['up_median_ctrl'], result['up_median_stim']],
                           [reference.median_ctrl, reference.median_stim], rtol=1e-9,
                           equal_nan=True)
        earlier = [split.loc[(row.session, group), ['median_ctrl', 'median_stim',
                                                    'median_stim_minus_ctrl']].to_numpy(float)
                   for group in ('ctrl_up', 'other')]
        matched_split += int(np.allclose(
            np.concatenate(earlier),
            [result[f'{group}_{column}'] for group in ('up', 'other')
             for column in ('median_ctrl', 'median_stim', 'acr_change')], rtol=1e-9, equal_nan=True))
        rows.append(result)
        acrs.append(session)
        print(f'{row.session}: ctrl-Up change {result["up_median_change"]:.3g}, ctrl-Other change '
              f'{result["other_median_change"]:.3g}', flush=True)
    table = pd.DataFrame(rows)
    table['up_pct_change'] = fraction.dlight_stim_minus_ctrl_pp.reindex(table.rec_id).to_numpy()
    table['strength'] = strength.strength.reindex(table.rec_id).to_numpy()
    pd.concat(acrs).to_csv(acr_output, index=False)
    table.to_csv(output, index=False)
    make_figure(table, figure)
    append_log(table, matched_split)


if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
