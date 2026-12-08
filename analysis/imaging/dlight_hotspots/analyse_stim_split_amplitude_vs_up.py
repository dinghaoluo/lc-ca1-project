'''
Created on Tue Dec 8 2026

relate the stim change in dLight amplitude to the change in Up fraction on separate stim events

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
from scipy.stats import spearmanr
from threadpoolctl import threadpool_limits

import compare_ctrl_stim_dlight as comparison
from amplitude_ctrl_stim import stim_amplitude
from analyse_axon_response_vs_up import EXACT_P_NOTE, spearman_test
from grid_response_test import classify_up, quantify_grid_response
from up_fraction_ctrl_stim import N_DRAWS, N_SHUFFLE, SEED, SESSION_ROOT, stimulation_response

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
# (half giving % Up, half giving the amplitude)
SPLITS      = ((1, 2), (2, 1))


#%% one session
def ctrl_up(traces, frames):
    tested = quantify_grid_response(traces, frames, n_shuffle=N_SHUFFLE, seed=SEED)
    up, _ = classify_up(tested['amplitude'], tested['effect_size'], tested['shuffle_amplitude'],
                        np.zeros(len(traces), dtype=bool))
    return up


def session_row(row, saved_fraction, saved_amplitude):
    recname = row.session
    folder = SESSION_ROOT / recname
    labels = pd.read_parquet(folder / f'{recname}_per_acr_trial.parquet')
    coords = labels[['grid_y', 'grid_x']].drop_duplicates().to_numpy(dtype=int)
    grids = coords[:, 0] * comparison.GRID_N + coords[:, 1]
    ctrl = labels.loc[labels.condition.eq('ctrl'), ['trial_index', 'onset_frame']].drop_duplicates()
    ctrl_frames = ctrl.onset_frame.to_numpy(dtype=int)
    events = comparison.load_events(recname)
    stim_frames = events.onset_frame.to_numpy(dtype=int)
    response_start = 60 + int(round(row.max_stim_duration_s * comparison.SAMP_FREQ)) + 1
    traces = np.load(folder / 'single_trial_regression' / 'dff_corrected_dlight.npy', mmap_mode='r')
    traces = np.asarray(traces).reshape(comparison.GRID_N ** 2, -1)[grids]
    frame_mask = comparison.build_stim_mask(events, traces.shape[1])

    # the dLight-defined Up ACRs of amplitude_ctrl_stim_dlight_up.csv, from its two ctrl halves
    ctrl_halves = np.array_split(np.random.RandomState(SEED).permutation(
        ctrl.onset_frame.drop_duplicates().to_numpy(dtype=int)), 2)
    amplitude = stim_amplitude(traces, stim_frames, frame_mask, response_start)
    selected = (ctrl_up(traces, ctrl_halves[0]) | ctrl_up(traces, ctrl_halves[1])) \
        & np.isfinite(amplitude)
    assert selected.sum() == saved_amplitude.n_paired_acr
    if selected.any():
        assert np.isclose(np.median(amplitude[selected]), saved_amplitude.median_stim)
    stim_up, _ = stimulation_response(traces, stim_frames, frame_mask, response_start)
    assert np.isclose(100 * stim_up.mean(), saved_fraction.dlight_stim_up_pct)

    result = dict(rec_id=recname, animal=row.animal, n_stim_events=len(stim_frames),
                  n_up_acr=int(selected.sum()), ctrl_amplitude=saved_amplitude.median_ctrl,
                  ctrl_up_pct_saved=saved_fraction.dlight_ctrl_up_pct)
    halves = np.array_split(np.random.RandomState(SEED).permutation(stim_frames), 2)
    for number, half in enumerate(halves, 1):
        stim_up, _ = stimulation_response(traces, half, frame_mask, response_start)
        values = stim_amplitude(traces, half, frame_mask, response_start)[selected]
        assert np.isfinite(values).all()
        # the Up rate grows with the trial number, so each ctrl draw has as many trials as the half
        rng = np.random.RandomState(SEED)
        draws = [rng.choice(ctrl_frames, len(half), replace=False) for _ in range(N_DRAWS)]
        result[f'n_events_{number}'] = len(half)
        result[f'stim_up_pct_{number}'] = 100 * stim_up.mean()
        result[f'ctrl_up_pct_{number}'] = float(np.mean(
            [100 * ctrl_up(traces, frames).mean() for frames in draws]))
        result[f'stim_amplitude_{number}'] = float(np.median(values)) if selected.any() else np.nan
    return result


#%% correlations
def split_changes(table, up_half, amplitude_half, matched):
    ctrl_pct = table[f'ctrl_up_pct_{up_half}'] if matched else table.ctrl_up_pct_saved
    return pd.DataFrame(dict(
        animal=table.animal,
        amplitude=table[f'stim_amplitude_{amplitude_half}'] - table.ctrl_amplitude,
        up_pct=table[f'stim_up_pct_{up_half}'] - ctrl_pct,
    )).dropna()


def correlation_line(table, label, animal=None, matched=True):
    texts, rhos = [], []
    for number, (up_half, amplitude_half) in enumerate(SPLITS, 1):
        changes = split_changes(table, up_half, amplitude_half, matched)
        if animal is not None:
            changes = changes.loc[changes.animal.eq(animal)]
        rho, pvalue = spearman_test(changes.amplitude, changes.up_pct)
        texts.append(f'split {number} rho={rho:.3g}, p={pvalue:.3g}')
        rhos.append(rho)
    n_animals = f', n={changes.animal.nunique()} animals' if animal is None else ''
    return (f'{label}: {"; ".join(texts)}; mean rho={np.mean(rhos):.3g}; n={len(changes)} sessions'
            f'{n_animals}.')


def append_log(table, all_events):
    half_sizes = table[['n_events_1', 'n_events_2']].to_numpy()
    no_amplitude = table.loc[table.n_up_acr.eq(0), 'rec_id']
    lines = [
        '', '## 8 December 2026: amplitude change against Up change on separate stim events', '',
        f'{comparison.EXCLUSION_NOTE} The stim minus ctrl dLight amplitude and the stim minus ctrl '
        f'% Up had been measured on the same stim events, so trial noise could carry part of their '
        f'correlation. I split the stim events of each session into two random halves '
        f'(RandomState({SEED})). Split 1 takes % Up over all ACRs from the first half and the '
        f'median amplitude of the dLight-defined Up ACRs from the second; split 2 swaps them. The '
        f'ctrl % Up is recomputed with as many ctrl trials per draw as the half has stim events '
        f'({N_DRAWS} draws), because the Up rate depends on the trial number; the ctrl amplitude is '
        f'the saved held-out value. The halves hold {half_sizes.min()} to {half_sizes.max()} events '
        f'(median {np.median(half_sizes):g}). With all events the recomputed ACR counts, median '
        f'stim amplitudes and stim % Up match the saved tables in every session. '
        f'{", ".join(no_amplitude)} has no ctrl-Up ACR and drops out. The split removes the '
        f'coupling through shared stim events only; both changes still subtract ctrl values from '
        f'the same ctrl trials. {EXACT_P_NOTE}', '',
        correlation_line(table, 'All sessions'),
    ]
    lines += [correlation_line(table, animal, animal=animal)
              for animal in sorted(table.animal.unique())]
    test = spearmanr(all_events.amplitude, all_events.up_pct)
    lines += [
        f'With all events used for both, the same sessions give rho={test.statistic:.3g}, '
        f'p={test.pvalue:.3g}.',
        correlation_line(table, 'With the saved ctrl % Up (full event count) instead',
                         matched=False),
        '', 'Per-session results: outputs/da_hotspots/stim_split_amplitude_vs_up.csv.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'stim_split_amplitude_vs_up.csv'
    if output.exists():
        raise FileExistsError(output)
    fraction = pd.read_csv(OUTPUT_ROOT / 'up_fraction_ctrl_stim.csv').set_index('rec_id')
    amplitude = pd.read_csv(OUTPUT_ROOT / 'amplitude_ctrl_stim_dlight_up.csv')
    amplitude = amplitude.loc[amplitude.channel.eq('dlight')].set_index('rec_id')
    rows = []
    for _, row in comparison.final_sessions().iterrows():
        rows.append(session_row(row, fraction.loc[row.session], amplitude.loc[row.session]))
        print(f'{row.session}: stim % Up {rows[-1]["stim_up_pct_1"]:.3g} / '
              f'{rows[-1]["stim_up_pct_2"]:.3g}', flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(output, index=False)
    all_events = pd.DataFrame(dict(
        amplitude=(amplitude.median_stim - amplitude.median_ctrl).reindex(table.rec_id).to_numpy(),
        up_pct=fraction.dlight_stim_minus_ctrl_pp.reindex(table.rec_id).to_numpy(),
    )).dropna()
    append_log(table, all_events)


if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
