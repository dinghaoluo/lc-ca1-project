'''
Created on Tue Dec 8 2026

relate the stimulation response of the ACR-averaged corrected dLight to the dLight Up fraction

@author: Dinghao Luo
'''

#%% imports
import sys
from math import factorial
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
from scipy.stats import spearmanr
from threadpoolctl import threadpool_limits

import compare_ctrl_stim_dlight as comparison
from grid_response_test import align_trials
from plot_panel_mean_shift_v2 import star_code
from up_fraction_ctrl_stim import SESSION_ROOT

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
TIME        = (np.arange(360) - 60) / comparison.SAMP_FREQ
PAIRS       = (('axon_response', 'stim_up_pct', 'ACR-mean dLight response to stimulation',
                'Stim % Up ACRs'),
               ('amplitude_change', 'up_pct_change', 'Stim minus ctrl dLight amplitude',
                'Stim minus ctrl % Up ACRs'))


#%% stimulation response
def event_response(trace, onsets, max_duration_s):
    # the windows of analyse_field_vs_up_fraction.py, on its -2 to 10 s axis
    aligned = align_trials(trace[None, :], onsets, bef=2, aft=10)[0]
    baseline = (TIME >= -1) & (TIME < 0)
    response = (TIME >= max_duration_s) & (TIME < max_duration_s + 1)
    values = np.nanmean(aligned[:, response], axis=1) - np.nanmean(aligned[:, baseline], axis=1)
    return float(np.nanmedian(values))


def session_row(row):
    recname = row.session
    folder = SESSION_ROOT / recname
    labels = pd.read_parquet(folder / f'{recname}_per_acr_trial.parquet',
                             columns=['grid_y', 'grid_x'])
    coords = labels.drop_duplicates().to_numpy(dtype=int)
    grids = coords[:, 0] * comparison.GRID_N + coords[:, 1]
    onsets = comparison.load_events(recname).onset_frame.to_numpy(dtype=int)
    regression = folder / 'single_trial_regression'

    corrected = np.load(regression / 'corrected_dlight_trace.npy', mmap_mode='r')
    corrected = corrected.reshape(comparison.GRID_N ** 2, -1)[grids]
    mean_f = np.nanmean(corrected, axis=0)
    # percentile_dff_cpu divides by a 9000-frame rolling 20th percentile, which must stay
    # above zero for the ACR mean to have a dF/F at all
    baseline_min = pd.Series(mean_f).rolling(9000, center=True, min_periods=1).quantile(0.2).min()
    dff = np.load(regression / 'dff_corrected_dlight.npy', mmap_mode='r')
    dff = dff.reshape(comparison.GRID_N ** 2, -1)[grids].astype(float)
    acr_sd = np.nanstd(dff, axis=1)
    result = dict(rec_id=recname, animal=row.animal, n_acr=len(grids), n_events=len(onsets),
                  n_negative_acr=int((np.nanmedian(corrected, axis=1) <= 0).sum()),
                  median_mean_f=float(np.nanmedian(mean_f)), baseline_min=float(baseline_min),
                  acr_sd_max_over_median=float(np.nanmax(acr_sd) / np.nanmedian(acr_sd)),
                  axon_response=np.nan,
                  axon_response_mean_dff=event_response(np.nanmean(dff, axis=0), onsets,
                                                        row.max_stim_duration_s))
    if baseline_min > 0:
        result['axon_response'] = event_response(
            comparison.percentile_dff_cpu(mean_f[None, :])[0], onsets, row.max_stim_duration_s)
    return result


#%% figure and report
EXACT_P_NOTE = ('Where rho is 1, p is the exact permutation value 2/n! (n sessions, no ties), since '
                'the t-approximation used by spearmanr breaks down there; all other p values are '
                'that t-approximation.')


def spearman_test(x, y):
    test = spearmanr(x, y)
    if np.isclose(abs(test.statistic), 1):
        # of the n! pairings only the same and the reversed ranking reach |rho| = 1
        assert x.is_unique and y.is_unique
        return test.statistic, 2 / factorial(len(x))
    return test.statistic, test.pvalue


def spearman_text(table, x, y):
    finite = table.dropna(subset=[x, y])
    rho, pvalue = spearman_test(finite[x], finite[y])
    within = []
    for animal, group in finite.groupby('animal'):
        animal_rho, animal_p = spearman_test(group[x], group[y])
        within.append(f'{animal} rho={animal_rho:.3g}, p={animal_p:.3g}, n={len(group)}')
    return (f'Spearman rho={rho:.6g}, p={pvalue:.6g}; n={len(finite)} sessions, '
            f'n={finite.animal.nunique()} animals. Within animals: {"; ".join(within)}.')


def make_figure(table, path):
    figure, axes = plt.subplots(1, 2, figsize=(8.4, 3.6))
    colours = {animal: f'C{i}' for i, animal in enumerate(sorted(table.animal.unique()))}
    for axis, (x, y, xlabel, ylabel) in zip(axes, PAIRS):
        finite = table.dropna(subset=[x, y])
        for animal, group in finite.groupby('animal'):
            axis.scatter(group[x], group[y], s=18, color=colours[animal], label=animal)
        test = spearmanr(finite[x], finite[y])
        axis.text(0.5, 1.03, star_code(test.pvalue), transform=axis.transAxes, ha='center')
        axis.set_xlabel(xlabel)
        axis.set_ylabel(ylabel)
        axis.spines[['top', 'right']].set_visible(False)
    axes[0].legend(frameon=False, fontsize=8)
    figure.tight_layout()
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)


def append_log(table):
    ratio = table.acr_sd_max_over_median
    excluded = table.loc[table.axon_response.isna()]
    no_amplitude = table.loc[table.amplitude_change.isna(), 'rec_id']
    lines = [
        '', '## 8 December 2026: axon-associated stimulation response against Up fraction after the '
        'session exclusion', '',
        f'{comparison.EXCLUSION_NOTE} '
        f'The ACRs are the axon-containing grids of each session. For each of the {len(table)} '
        f'sessions I averaged the corrected dLight fluorescence (corrected_dlight_trace.npy) over '
        f'the ACRs and took dF/F of that mean with percentile_dff_cpu, the function that made the '
        f'per-ACR dF/F, so the trace is built from mean fluorescence as a whole-field trace is. '
        f'Averaging the saved per-ACR dF/F instead lets a few ACRs whose corrected baseline sits '
        f'near zero carry the mean: the largest ACR dF/F SD of a session is a median of '
        f'{ratio.median():.3g} times the median ACR SD (range {ratio.min():.3g} to '
        f'{ratio.max():.3g}). percentile_dff_cpu also sets frames beyond the mean + 5 SD of the '
        f'trace it is given to NaN, which on a single mean trace can drop the largest '
        f'post-stimulation values from the window means. The response uses the windows of '
        f'analyse_field_vs_up_fraction.py on its -2 to 10 s axis: mean over [0, 1) s after the '
        f'longest stimulation of the session ends minus mean over [-1, 0) s before onset, per '
        f'event, then the session median. Stimulation frames are NaN in the corrected traces. '
        f'{EXACT_P_NOTE}',
    ]
    if len(excluded):
        lines.append(
            'Left out, because the rolling 20th percentile that dF/F divides by reaches zero or '
            'below: ' + '; '.join(f'{row.rec_id} (ACR-mean corrected fluorescence median '
                                 f'{row.median_mean_f:.3g}, rolling baseline down to '
                                 f'{row.baseline_min:.3g}, {row.n_negative_acr} of {row.n_acr} '
                                 f'ACRs with a negative median)' for row in excluded.itertuples())
            + '. A negative corrected baseline flips the sign of dF/F, so the per-ACR dF/F and Up '
              'calls of such a session in the other ctrl and stim analyses are suspect as well.'
        )
    lines += [
        '',
        'ACR-mean response against stim % Up: ' + spearman_text(table, 'axon_response',
                                                                 'stim_up_pct'),
        'Stim minus ctrl dLight amplitude against stim minus ctrl % Up: '
        + spearman_text(table, 'amplitude_change', 'up_pct_change')
        + (f' {", ".join(no_amplitude)} has no paired amplitude.' if len(no_amplitude) else ''),
        'With the saved per-ACR dF/F averaged instead, ACR-mean response against stim % Up: '
        + spearman_text(table, 'axon_response_mean_dff', 'stim_up_pct'),
        'For comparison, the whole-field response of 4 December gave rho=0.0422, p=0.796 '
        'against stim % Up, n=40 sessions, before the exclusion.',
        '', 'Figure: figures/dlight_hotspots/axon_response_vs_up.png.',
        'Per-session results: outputs/da_hotspots/axon_response_vs_up.csv.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'axon_response_vs_up.csv'
    figure = FIGURE_ROOT / 'axon_response_vs_up.png'
    for path in (output, figure):
        if path.exists():
            raise FileExistsError(path)
    fraction = pd.read_csv(OUTPUT_ROOT / 'up_fraction_ctrl_stim.csv').set_index('rec_id')
    amplitude = pd.read_csv(OUTPUT_ROOT / 'amplitude_ctrl_stim_dlight_up.csv')
    amplitude = amplitude.loc[amplitude.channel.eq('dlight')].set_index('rec_id')
    rows = []
    for _, row in comparison.final_sessions().iterrows():
        rows.append(session_row(row))
        print(f'{row.session}: ACR-mean response {rows[-1]["axon_response"]:.3g}', flush=True)
    table = pd.DataFrame(rows)
    table['stim_up_pct'] = fraction.dlight_stim_up_pct.reindex(table.rec_id).to_numpy()
    table['up_pct_change'] = fraction.dlight_stim_minus_ctrl_pp.reindex(table.rec_id).to_numpy()
    table['amplitude_change'] = (amplitude.median_stim - amplitude.median_ctrl) \
        .reindex(table.rec_id).to_numpy()
    table.to_csv(output, index=False)
    make_figure(table, figure)
    append_log(table)


if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
