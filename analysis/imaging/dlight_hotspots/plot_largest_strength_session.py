'''
Created on Thu Dec 10 2026

map the session with the largest stim minus ctrl ACR-mean response on the ACR grid, and recompute
that strength as the median over ACRs of each ACR's own dF/F response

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
from scipy.stats import spearmanr
from threadpoolctl import threadpool_limits

import compare_ctrl_stim_dlight as comparison
from analyse_axon_response_vs_up import event_response
from grid_response_test import classify_up, quantify_grid_response
from up_fraction_ctrl_stim import N_DRAWS, N_SHUFFLE, SEED, SESSION_ROOT, stimulation_test

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
SESSION     = 'A146i-20250911-01'
MAPS        = (('median_f', 'Median corrected F', 'viridis'),
               ('ctrl_amplitude', 'Ctrl amplitude (dF/F)', 'RdBu_r'),
               ('stim_amplitude', 'Stim amplitude (dF/F)', 'RdBu_r'),
               ('stim_sd', 'Stim trial-to-trial SD', 'magma'),
               ('ctrl_up', 'Ctrl Up, fraction of draws', 'Greys'),
               ('stim_up', 'Stim Up', 'Greys'))


#%% inputs of a session
def session_inputs(row):
    recname = row.session
    folder = SESSION_ROOT / recname
    labels = pd.read_parquet(folder / f'{recname}_per_acr_trial.parquet')
    coords = labels[['grid_y', 'grid_x']].drop_duplicates().to_numpy(dtype=int)
    grids = coords[:, 0] * comparison.GRID_N + coords[:, 1]
    ctrl = labels.loc[labels.condition.eq('ctrl'), ['trial_index', 'onset_frame']].drop_duplicates()
    events = comparison.load_events(recname)
    traces = np.load(folder / 'single_trial_regression' / 'dff_corrected_dlight.npy', mmap_mode='r')
    traces = np.asarray(traces.reshape(comparison.GRID_N ** 2, -1)[grids], dtype=float)
    return coords, ctrl, events, traces


#%% strength per ACR
def acr_changes(traces, ctrl, events, max_duration_s):
    stim_frames = events.onset_frame.to_numpy(dtype=int)
    # the 40 ctrl draws of analyse_strength_vs_spatial.py, 20 from each ctrl half
    rng = np.random.RandomState(SEED)
    halves = np.array_split(rng.permutation(ctrl.onset_frame.drop_duplicates().to_numpy(dtype=int)), 2)
    draws = [half[rng.choice(len(half), len(stim_frames), replace=False)]
             for half in halves for _ in range(N_DRAWS)]
    return np.array([event_response(trace, stim_frames, max_duration_s)
                     - np.mean([event_response(trace, frames, 0) for frames in draws])
                     for trace in traces])


def acr_strength(row):
    _, ctrl, events, traces = session_inputs(row)
    strength = acr_changes(traces, ctrl, events, row.max_stim_duration_s)
    return np.nanmedian(strength), int(np.isfinite(strength).sum())


#%% maps of one session
def session_maps(row, saved):
    coords, ctrl, events, traces = session_inputs(row)
    ctrl_frames = ctrl.onset_frame.to_numpy(dtype=int)
    stim_frames = events.onset_frame.to_numpy(dtype=int)
    no_edge = np.zeros(len(traces), dtype=bool)
    # the 20 equal-number ctrl draws of up_fraction_ctrl_stim.py
    rng = np.random.RandomState(SEED)
    draws = [rng.choice(ctrl_frames, len(stim_frames), replace=False) for _ in range(N_DRAWS)]
    ctrl_up, ctrl_amplitude = [], []
    for frames in draws:
        tested = quantify_grid_response(traces, frames, n_shuffle=N_SHUFFLE, seed=SEED)
        ctrl_up.append(classify_up(tested['amplitude'], tested['effect_size'],
                                   tested['shuffle_amplitude'], no_edge)[0])
        ctrl_amplitude.append(tested['amplitude'])
    response_start = 60 + int(round(row.max_stim_duration_s * comparison.SAMP_FREQ)) + 1
    tested = stimulation_test(traces, stim_frames,
                              comparison.build_stim_mask(events, traces.shape[1]), response_start)
    stim_up = classify_up(tested['amplitude'], tested['effect_size'], tested['shuffle_amplitude'],
                          no_edge)[0]
    assert np.isclose(100 * np.mean(ctrl_up), saved.dlight_ctrl_up_pct)
    assert np.isclose(100 * stim_up.mean(), saved.dlight_stim_up_pct)
    corrected = np.load(SESSION_ROOT / row.session / 'single_trial_regression'
                        / 'corrected_dlight_trace.npy', mmap_mode='r')
    corrected = corrected.reshape(comparison.GRID_N ** 2, -1)[coords[:, 0] * comparison.GRID_N
                                                                + coords[:, 1]]
    return pd.DataFrame(dict(
        grid_y=coords[:, 0], grid_x=coords[:, 1], median_f=np.nanmedian(corrected, axis=1),
        ctrl_amplitude=np.nanmean(ctrl_amplitude, axis=0), stim_amplitude=tested['amplitude'],
        stim_sd=np.nanstd(tested['trial_amplitude'], axis=1, ddof=1),
        ctrl_up=np.mean(ctrl_up, axis=0), stim_up=stim_up.astype(float)))


#%% figure and report
def make_figure(maps, path):
    figure, axes = plt.subplots(2, 3, figsize=(10.5, 6.6))
    for axis, (column, title, colours) in zip(axes.flat, MAPS):
        grid = np.full((comparison.GRID_N, comparison.GRID_N), np.nan)
        grid[maps.grid_y, maps.grid_x] = maps[column]
        values = maps[column].dropna()
        if colours == 'RdBu_r':
            # the outlier ACRs would otherwise set the scale
            limit = np.percentile(np.abs(values), 98)
            low, high = -limit, limit
        elif colours == 'Greys':
            low, high = 0, 1
        else:
            low, high = np.percentile(values, [2, 98])
        cmap = plt.get_cmap(colours).copy()
        cmap.set_bad('0.9')
        image = axis.imshow(grid, cmap=cmap, vmin=low, vmax=high)
        figure.colorbar(image, ax=axis, fraction=0.046, pad=0.04)
        axis.set_title(title, fontsize=9)
        axis.set_xticks([])
        axis.set_yticks([])
    figure.suptitle(SESSION, fontsize=10)
    figure.tight_layout()
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)


def spread(values):
    low, median, high = np.percentile(values.dropna(), [25, 50, 75])
    return f'{median:.3g} [{low:.3g}, {high:.3g}]'


def append_log(maps, strengths, saved):
    session = strengths.set_index('rec_id').loc[SESSION]
    rho, pvalue = spearmanr(maps.median_f, maps.stim_amplitude, nan_policy='omit')
    up = maps.loc[maps.stim_up.eq(1)]
    across = spearmanr(strengths.strength, strengths.median_acr_strength)
    lines = [
        '', f'## 10 December 2026: maps of {SESSION}, the session with the largest strength', '',
        f'{comparison.EXCLUSION_NOTE} {SESSION} has the largest stim minus ctrl ACR-mean response '
        f'({session.strength:.3g}; strength_vs_spatial.csv) with {saved.n_stim_events} stim '
        f'events and {saved.n_ctrl_available} ctrl trials over {len(maps)} ACRs. The maps use '
        f'the per-ACR dF/F of the Up tests: the ctrl amplitude and the ctrl Up fraction come from '
        f'the {N_DRAWS} equal-number ctrl draws of up_fraction_ctrl_stim.py (mean amplitude over '
        f'draws, fraction of draws called Up; their mean reproduces the saved ctrl % Up, '
        f'{saved.dlight_ctrl_up_pct:.3g}%), the stim amplitude, its SD over events and the stim '
        f'Up call from the stimulation test over all events (reproducing the saved '
        f'{saved.dlight_stim_up_pct:.3g}%). The amplitude colour scales stop at the 98th '
        f'percentile of the absolute value.', '',
        f'Across ACRs, median [IQR]: median corrected F {spread(maps.median_f)}; ctrl amplitude '
        f'{spread(maps.ctrl_amplitude)}; stim amplitude {spread(maps.stim_amplitude)}, below 0 in '
        f'{(maps.stim_amplitude < 0).sum()} of {maps.stim_amplitude.notna().sum()} ACRs; stim SD '
        f'{spread(maps.stim_sd)}. The {len(up)} stim-Up ACRs have stim amplitudes of '
        f'{", ".join(f"{value:.3g}" for value in up.stim_amplitude)} and median F of '
        f'{", ".join(f"{value:.3g}" for value in up.median_f)}. I added the Spearman rho across '
        f'ACRs between median F and stim amplitude, as a check on whether the bright ACRs that '
        f'dominate the ACR-mean trace respond differently from the rest: rho={rho:.3g}, '
        f'p={pvalue:.3g}, n={maps[["median_f", "stim_amplitude"]].dropna().shape[0]} ACRs.', '',
        f'Strength recomputed per ACR: each ACR\'s own dF/F goes through event_response of '
        f'analyse_axon_response_vs_up.py, stim over all events minus ctrl averaged over the '
        f'{2 * N_DRAWS} draws of strength_vs_spatial.csv, and the session value is the median over '
        f'ACRs. For {SESSION} it is {session.median_acr_strength:.3g} over '
        f'{session.n_acr_finite} ACRs, rank {session.rank_median_acr:g} of {len(strengths)} '
        f'(largest first), against rank {session.rank_strength:g} for the ACR-mean strength. '
        f'Across sessions the two strengths have Spearman rho={across.statistic:.3g}, '
        f'p={across.pvalue:.3g}; n={len(strengths)} sessions, n={strengths.animal.nunique()} '
        f'animals; the per-ACR strength has median {strengths.median_acr_strength.median():.3g}, '
        f'range {strengths.median_acr_strength.min():.3g} to '
        f'{strengths.median_acr_strength.max():.3g}.', '',
        f'Figure: figures/dlight_hotspots/session_{SESSION.replace("-", "_")}.png.',
        f'Per ACR: outputs/da_hotspots/session_{SESSION.replace("-", "_")}_acrs.csv; per-session '
        f'strengths: outputs/da_hotspots/strength_median_acr.csv.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    name = SESSION.replace('-', '_')
    acr_output = OUTPUT_ROOT / f'session_{name}_acrs.csv'
    output = OUTPUT_ROOT / 'strength_median_acr.csv'
    figure = FIGURE_ROOT / f'session_{name}.png'
    for path in (acr_output, output, figure):
        if path.exists():
            raise FileExistsError(path)
    saved = pd.read_csv(OUTPUT_ROOT / 'up_fraction_ctrl_stim.csv').set_index('rec_id')
    strength = pd.read_csv(OUTPUT_ROOT / 'strength_vs_spatial.csv').set_index('rec_id')
    sessions = comparison.final_sessions()
    rows = []
    for _, row in sessions.iterrows():
        median, finite = acr_strength(row)
        rows.append(dict(rec_id=row.session, animal=row.animal,
                         strength=strength.loc[row.session, 'strength'],
                         median_acr_strength=median, n_acr_finite=finite))
        print(f'{row.session}: ACR-mean strength {rows[-1]["strength"]:.3g}, median over ACRs '
              f'{median:.3g}', flush=True)
    strengths = pd.DataFrame(rows)
    strengths['rank_strength'] = strengths.strength.rank(ascending=False)
    strengths['rank_median_acr'] = strengths.median_acr_strength.rank(ascending=False)
    assert strengths.set_index('rec_id').rank_strength[SESSION] == 1
    maps = session_maps(sessions.set_index('session', drop=False).loc[SESSION], saved.loc[SESSION])
    strengths.to_csv(output, index=False)
    maps.to_csv(acr_output, index=False)
    make_figure(maps, figure)
    append_log(maps, strengths, saved.loc[SESSION])


if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
