'''
Created on Wed Dec 9 2026

fit a single gain from the ctrl to the stim dLight response map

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
from scipy.stats import pearsonr, spearmanr
from threadpoolctl import threadpool_limits

import compare_ctrl_stim_dlight as comparison
from amplitude_ctrl_stim import stim_amplitude
from analyse_strength_vs_spatial import ctrl_map
from up_fraction_ctrl_stim import SEED, SESSION_ROOT

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT


#%% instrumental-variable gain
def iv_gain(stim, half_a, half_b):
    # the trial noise of half B is independent of the stim map and of half A, so it drops out of
    # both covariances instead of shrinking k as it would an ordinary regression slope
    return np.cov(stim, half_b)[0, 1] / np.cov(half_a, half_b)[0, 1]


def session_row(row):
    recname = row.session
    folder = SESSION_ROOT / recname
    labels = pd.read_parquet(folder / f'{recname}_per_acr_trial.parquet')
    coords = labels[['grid_y', 'grid_x']].drop_duplicates().to_numpy(dtype=int)
    grids = coords[:, 0] * comparison.GRID_N + coords[:, 1]
    ctrl_frames = labels.loc[labels.condition.eq('ctrl'), 'onset_frame'].drop_duplicates() \
        .to_numpy(dtype=int)
    events = comparison.load_events(recname)
    stim_frames = events.onset_frame.to_numpy(dtype=int)
    response_start = 60 + int(round(row.max_stim_duration_s * comparison.SAMP_FREQ)) + 1
    traces = np.load(folder / 'single_trial_regression' / 'dff_corrected_dlight.npy', mmap_mode='r')
    traces = np.asarray(traces).reshape(comparison.GRID_N ** 2, -1)[grids]

    # the ctrl halves of plot_panel_lc_stim_v2.py, each map the mean over all trials of its half
    halves = np.array_split(np.random.RandomState(SEED).permutation(ctrl_frames), 2)
    half_a, half_b = (ctrl_map(traces, half) for half in halves)
    stim = stim_amplitude(traces, stim_frames, comparison.build_stim_mask(events, traces.shape[1]),
                          response_start)
    finite = np.isfinite(stim) & np.isfinite(half_a) & np.isfinite(half_b)
    sd = np.nanstd(traces[finite], axis=1)
    stim, half_a, half_b = stim[finite], half_a[finite], half_b[finite]
    gain = iv_gain(stim, half_a, half_b)
    without_one = [iv_gain(*(np.delete(values, acr) for values in (stim, half_a, half_b)))
                   for acr in range(len(stim))]
    return dict(rec_id=recname, animal=row.animal, n_acr=len(grids), n_gain_acr=len(stim),
                gain=gain,
                gain_without_one=without_one[np.argmax(np.abs(np.subtract(without_one, gain)))],
                gain_sd_scaled=iv_gain(stim / sd, half_a / sd, half_b / sd),
                ctrl_map_r=pearsonr(half_a, half_b)[0], ctrl_map_rho=spearmanr(half_a, half_b)[0])


#%% report
def spread(values):
    low, median, high = np.percentile(values, [25, 50, 75])
    return (f'median {median:.3g}, IQR [{low:.3g}, {high:.3g}], range {values.min():.3g} to '
            f'{values.max():.3g}')


def append_log(table):
    flips = np.sign(table.gain) != np.sign(table.gain_without_one)
    moved = (table.gain_without_one - table.gain).abs() > 0.5 * table.gain.abs()
    lines = [
        '', '## 9 December 2026: a single gain from the ctrl to the stim response map', '',
        f'{comparison.EXCLUSION_NOTE} The model asks whether the stim map is one gain k times the '
        f'ctrl map. k is the instrumental-variable slope cov(stim map, ctrl map of half B) / '
        f'cov(ctrl map of half A, ctrl map of half B) across ACRs, with the ctrl halves of '
        f'plot_panel_lc_stim_v2.py (RandomState({SEED})), each half map the mean amplitude over all '
        f'trials of its half, and the stim map the mean amplitude over all stim events '
        f'(stim_amplitude). The split-half reliability is the Pearson r across ACRs between the '
        f'half maps, over the ACRs used for k, with the Spearman rho beside it because of the '
        f'outlier ACRs of the previous entry.', '',
        f'Ctrl map reliability: Pearson r {spread(table.ctrl_map_r)}; Spearman rho '
        f'{spread(table.ctrl_map_rho)}; n={len(table)} sessions, n={table.animal.nunique()} '
        f'animals.',
        f'k: {spread(table.gain)}; negative in {(table.gain < 0).sum()}. Leaving out the single ACR '
        f'that moves k most flips its sign in {flips.sum()} sessions and moves it by more than half '
        f'its value in {moved.sum()}. With each ACR\'s three maps divided by its dF/F SD, which '
        f'takes the leverage away from the outlier ACRs, k is {spread(table.gain_sd_scaled)}.', '',
        'Per session, k (ctrl map r): '
        + '; '.join(f'{row.rec_id} {row.gain:.3g} ({row.ctrl_map_r:.2g})'
                    for row in table.itertuples()) + '.', '',
        'The two ctrl half maps barely agree, so the denominator of k is mostly noise and k is not '
        'identified. I stopped before the simulation of stim trials from k x ctrl mean, since it '
        'would apply a gain of arbitrary size and sign rather than test one.', '',
        'Per-session results: outputs/da_hotspots/scaling_model.csv.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'scaling_model.csv'
    if output.exists():
        raise FileExistsError(output)
    rows = []
    for _, row in comparison.final_sessions().iterrows():
        rows.append(session_row(row))
        print(f'{row.session}: k {rows[-1]["gain"]:.3g}, ctrl map r {rows[-1]["ctrl_map_r"]:.3g}',
              flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(output, index=False)
    append_log(table)


if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
