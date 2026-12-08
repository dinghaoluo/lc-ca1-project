'''
Created on Tue Dec 8 2026

relate the first-lick delay on stim trials to the stim change in dLight Up ACRs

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
from scipy.stats import spearmanr, wilcoxon

import compare_ctrl_stim_dlight as comparison
from analyse_stim_first_lick import stimulation_trial_indices, trial_licks
from behaviour_functions import interpolate_frame_gaps
from plot_panel_mean_shift_v2 import star_code
from up_fraction_ctrl_stim import SESSION_ROOT

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
CHANGES     = (('up_pct_change', 'Stim minus ctrl % Up ACRs'),
               ('amplitude_change', 'Stim minus ctrl dLight amplitude'))


#%% one session
def session_delay(row):
    recname = row.session
    labels = pd.read_parquet(SESSION_ROOT / recname / f'{recname}_per_acr_trial.parquet')
    ctrl_trials = labels.loc[labels.condition.eq('ctrl'), ['trial_index', 'onset_frame']] \
        .drop_duplicates().trial_index.to_numpy(dtype=int)
    events = comparison.load_events(recname)
    behaviour = comparison.load_behaviour(row)
    frame_times = np.asarray(interpolate_frame_gaps(behaviour['frame_times'], 50), dtype=float)

    # the trial selection of analyse_stim_first_lick.py
    stim_trials = stimulation_trial_indices(behaviour, events, frame_times)
    stimulated = np.asarray(comparison.trial_statements(behaviour))[stim_trials] != '0'
    stim_lick, stim_aligned = trial_licks(behaviour, stim_trials)
    ctrl_lick, ctrl_aligned = trial_licks(behaviour, ctrl_trials)
    stim = stim_lick[stimulated & stim_aligned & np.isfinite(stim_lick)]
    ctrl = ctrl_lick[ctrl_aligned & np.isfinite(ctrl_lick)]
    return dict(rec_id=recname, animal=row.animal, n_stim_trials=len(stim),
                n_ctrl_trials=len(ctrl), mean_stim_first_lick_s=float(stim.mean()),
                mean_ctrl_first_lick_s=float(ctrl.mean()),
                median_stim_first_lick_s=float(np.median(stim)),
                median_ctrl_first_lick_s=float(np.median(ctrl)),
                delay_s=float(stim.mean() - ctrl.mean()))


#%% figure and report
def make_figure(table, path):
    figure, axes = plt.subplots(1, 3, figsize=(10.5, 3.4), sharey=True)
    colours = {animal: f'C{i}' for i, animal in enumerate(sorted(table.animal.unique()))}
    # one column, sessions spread in table order
    spread = np.linspace(-0.15, 0.15, len(table))
    axes[0].scatter(spread, table.delay_s, s=18, c=table.animal.map(colours).tolist())
    axes[0].plot([-0.25, 0.25], [table.delay_s.median()] * 2, 'k-', linewidth=2)
    test = wilcoxon(table.delay_s, alternative='two-sided')
    axes[0].text(0.5, 1.03, star_code(test.pvalue), transform=axes[0].transAxes, ha='center')
    axes[0].set_xlim(-0.6, 0.6)
    axes[0].set_xticks([])
    axes[0].set_xlabel('Sessions')
    axes[0].set_ylabel('Stim minus ctrl first lick (s)')
    for axis, (column, xlabel) in zip(axes[1:], CHANGES):
        finite = table.dropna(subset=[column])
        for animal, group in finite.groupby('animal'):
            axis.scatter(group[column], group.delay_s, s=18, color=colours[animal], label=animal)
        test = spearmanr(finite[column], finite.delay_s)
        axis.text(0.5, 1.03, star_code(test.pvalue), transform=axis.transAxes, ha='center')
        axis.set_xlabel(xlabel)
    axes[1].legend(frameon=False, fontsize=8)
    for axis in axes:
        axis.axhline(0, color='0.6', linestyle='--', linewidth=0.8)
        axis.spines[['top', 'right']].set_visible(False)
    figure.tight_layout()
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)


def append_log(table):
    test = wilcoxon(table.delay_s, alternative='two-sided')
    low, high = np.percentile(table.delay_s, [25, 75])
    lines = [
        '', '## 8 December 2026: first-lick delay on stim trials after the session exclusion', '',
        f'{comparison.EXCLUSION_NOTE} '
        f'The trials are those of analyse_stim_first_lick.py for the {len(table)} sessions '
        f'({table.animal.nunique()} animals): a stim event belongs to the stimulation-method trial '
        f'holding its offset frame, ctrl trials are the saved ctrl trials, and trials with a '
        f'repeated run onset or without a first lick after 0.5 s are left out. The trial counts '
        f'and the median first licks match stim_first_lick.csv in every session. The delay is the '
        f'mean first lick on stim trials minus the mean on ctrl trials. The % Up change is '
        f'dlight_stim_minus_ctrl_pp of up_fraction_ctrl_stim.csv and the amplitude change is '
        f'stim minus ctrl median dLight amplitude of amplitude_ctrl_stim_dlight_up.csv.', '',
        f'Delay: median={table.delay_s.median():.4g} s, IQR [{low:.4g}, {high:.4g}] s, positive '
        f'in {(table.delay_s > 0).sum()} of {len(table)}; two-sided Wilcoxon against 0 '
        f'W={test.statistic:.9g}, p={test.pvalue:.12g}; n={len(table)} sessions, '
        f'n={table.animal.nunique()} animals. Mean first lick across sessions: stim '
        f'{table.mean_stim_first_lick_s.mean():.4g} s, ctrl {table.mean_ctrl_first_lick_s.mean():.4g} s.',
    ]
    for column, label in CHANGES:
        finite = table.dropna(subset=[column])
        test = spearmanr(finite[column], finite.delay_s)
        missing = table.loc[table[column].isna(), 'rec_id']
        lines.append(
            f'Delay against {label[0].lower() + label[1:]}: Spearman rho={test.statistic:.6g}, '
            f'p={test.pvalue:.6g}; n={len(finite)} sessions, n={finite.animal.nunique()} animals'
            + (f' ({", ".join(missing)} has no paired amplitude).' if len(missing) else '.')
        )
    lines += ['', 'Figure: figures/dlight_hotspots/stim_first_lick_delay.png.',
              'Per-session results: outputs/da_hotspots/stim_first_lick_delay.csv.', '']
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'stim_first_lick_delay.csv'
    figure = FIGURE_ROOT / 'stim_first_lick_delay.png'
    for path in (output, figure):
        if path.exists():
            raise FileExistsError(path)
    saved = pd.read_csv(OUTPUT_ROOT / 'stim_first_lick.csv').set_index('rec_id')
    fraction = pd.read_csv(OUTPUT_ROOT / 'up_fraction_ctrl_stim.csv').set_index('rec_id')
    amplitude = pd.read_csv(OUTPUT_ROOT / 'amplitude_ctrl_stim_dlight_up.csv')
    amplitude = amplitude.loc[amplitude.channel.eq('dlight')].set_index('rec_id')
    rows = []
    for _, row in comparison.final_sessions().iterrows():
        rows.append(session_delay(row))
        for column in ('n_stim_trials', 'n_ctrl_trials', 'median_stim_first_lick_s',
                       'median_ctrl_first_lick_s'):
            assert np.isclose(rows[-1][column], saved.loc[row.session, column])
        print(f'{row.session}: delay {rows[-1]["delay_s"]:.3g} s over '
              f'{rows[-1]["n_stim_trials"]} stim and {rows[-1]["n_ctrl_trials"]} ctrl trials', flush=True)
    table = pd.DataFrame(rows)
    table['up_pct_change'] = fraction.dlight_stim_minus_ctrl_pp.reindex(table.rec_id).to_numpy()
    table['amplitude_change'] = (amplitude.median_stim - amplitude.median_ctrl) \
        .reindex(table.rec_id).to_numpy()
    table.to_csv(output, index=False)
    make_figure(table, figure)
    append_log(table)


if __name__ == '__main__':
    main()
