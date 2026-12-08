'''
Created on Tue Dec 8 2026

compare stim Up calls between ctrl-Up and ctrl-Other ACRs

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
from scipy.stats import wilcoxon
from threadpoolctl import threadpool_limits

import compare_ctrl_stim_dlight as comparison
from grid_response_test import classify_up, quantify_grid_response
from plot_panel_mean_shift_v2 import star_code
from up_fraction_ctrl_stim import N_DRAWS, N_SHUFFLE, SEED, SESSION_ROOT, stimulation_response

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT


#%% per-ACR calls
def session_calls(row):
    recname = row.session
    folder = SESSION_ROOT / recname
    labels = pd.read_parquet(folder / f'{recname}_per_acr_trial.parquet')
    coords = labels[['grid_y', 'grid_x']].drop_duplicates().to_numpy(dtype=int)
    grids = coords[:, 0] * comparison.GRID_N + coords[:, 1]
    ctrl_frames = labels.loc[labels.condition.eq('ctrl'), ['trial_index', 'onset_frame']] \
        .drop_duplicates().onset_frame.to_numpy(dtype=int)
    events = comparison.load_events(recname)
    stim_frames = events.onset_frame.to_numpy(dtype=int)
    response_start = 60 + int(round(row.max_stim_duration_s * comparison.SAMP_FREQ)) + 1
    # the draws of up_fraction_ctrl_stim.py, made before either channel is tested
    rng = np.random.RandomState(SEED)
    draws = [rng.choice(ctrl_frames, len(stim_frames), replace=False) for _ in range(N_DRAWS)]

    traces = np.load(folder / 'single_trial_regression' / 'dff_corrected_dlight.npy', mmap_mode='r')
    traces = np.asarray(traces).reshape(comparison.GRID_N ** 2, -1)[grids]
    frame_mask = comparison.build_stim_mask(events, traces.shape[1])
    stim_up, _ = stimulation_response(traces, stim_frames, frame_mask, response_start)
    ctrl_up = []
    for frames in draws:
        tested = quantify_grid_response(traces, frames, n_shuffle=N_SHUFFLE, seed=SEED)
        up, _ = classify_up(tested['amplitude'], tested['effect_size'],
                            tested['shuffle_amplitude'], np.zeros(len(grids), dtype=bool))
        ctrl_up.append(up)
    return stim_up, np.asarray(ctrl_up)


def overlap_row(row, stim_up, ctrl_up):
    n_acr = len(stim_up)
    n_ctrl_up = ctrl_up.sum(axis=1)
    both = (ctrl_up & stim_up).sum(axis=1)
    stim_from_other = (~ctrl_up & stim_up).sum(axis=1)
    # each equal-count draw is one ctrl call; a draw without ctrl-Up ACRs has no ctrl-Up fraction
    from_up = both[n_ctrl_up > 0] / n_ctrl_up[n_ctrl_up > 0]
    expected = n_ctrl_up.mean() * stim_up.sum() / n_acr
    return dict(rec_id=row.session, animal=row.animal, n_acr=n_acr,
                n_stim_up=int(stim_up.sum()), mean_n_ctrl_up=float(n_ctrl_up.mean()),
                n_draws_with_ctrl_up=int((n_ctrl_up > 0).sum()),
                ctrl_up_pct=float(100 * ctrl_up.mean()), stim_up_pct=float(100 * stim_up.mean()),
                ctrl_up_stim_up_fraction=float(from_up.mean()) if len(from_up) else np.nan,
                ctrl_other_stim_up_fraction=float(np.mean(stim_from_other / (n_acr - n_ctrl_up))),
                observed_overlap=float(both.mean()), expected_overlap=float(expected),
                observed_over_expected=float(both.mean() / expected) if expected > 0 else np.nan)


#%% figure and report
def make_figure(paired, path):
    figure, axis = plt.subplots(figsize=(3.2, 3.4))
    values = paired[['ctrl_up_stim_up_fraction', 'ctrl_other_stim_up_fraction']].to_numpy()
    axis.plot([0, 1], values.T, color='0.75', linewidth=0.6)
    axis.plot([0, 1], np.median(values, axis=0), 'ko-', linewidth=2)
    test = wilcoxon(values[:, 0], values[:, 1], alternative='two-sided')
    axis.text(0.5, 1.03, star_code(test.pvalue), transform=axis.transAxes, ha='center')
    axis.set_xticks([0, 1], ['ctrl-Up', 'ctrl-Other'])
    axis.set_xlim(-0.25, 1.25)
    axis.set_ylabel('Fraction Up in stim')
    axis.spines[['top', 'right']].set_visible(False)
    figure.tight_layout()
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)


def append_log(table, paired):
    test = wilcoxon(paired.ctrl_up_stim_up_fraction, paired.ctrl_other_stim_up_fraction,
                    alternative='two-sided')
    ratios = table.observed_over_expected.dropna()
    low, median, high = np.percentile(ratios, [25, 50, 75])
    missing = table.loc[~table.rec_id.isin(paired.rec_id), 'rec_id']
    lines = [
        '', '## 8 December 2026: overlap of ctrl and stim Up ACRs after the session exclusion', '',
        f'{comparison.EXCLUSION_NOTE} '
        f'I re-made the per-ACR dLight calls of up_fraction_ctrl_stim.py for the {len(table)} '
        f'sessions ({table.animal.nunique()} animals): stim Up on all stimulation events with its '
        f'mask and windows, ctrl Up on each of the {N_DRAWS} equal-number ctrl draws of '
        f'RandomState({SEED}). The recomputed percentages match the saved table in every session. '
        f'Each draw is one ctrl call, so the fraction of ctrl-Up ACRs that are Up in stim is the '
        f'mean over draws with at least one ctrl-Up ACR, and likewise for ctrl-Other ACRs over all '
        f'draws. The hypergeometric expectation of the overlap is (ctrl-Up count x stim-Up count) / '
        f'ACR count, with the ctrl-Up count averaged over draws; the observed overlap is averaged '
        f'over the same draws.', '',
        f'Fraction Up in stim: ctrl-Up ACRs median={paired.ctrl_up_stim_up_fraction.median():.6g}, '
        f'ctrl-Other ACRs median={paired.ctrl_other_stim_up_fraction.median():.6g}, median paired '
        f'difference={(paired.ctrl_up_stim_up_fraction - paired.ctrl_other_stim_up_fraction).median():.6g}; '
        f'two-sided Wilcoxon W={test.statistic:.9g}, p={test.pvalue:.12g}; n={len(paired)} sessions, '
        f'n={paired.animal.nunique()} animals'
        + (f' ({", ".join(missing)} had no ctrl-Up ACR in any draw).' if len(missing) else '.'),
        f'Observed over expected overlap: median={median:.6g}, IQR [{low:.6g}, {high:.6g}], above 1 '
        f'in {(ratios > 1).sum()}; n={len(ratios)} sessions, '
        f'n={table.loc[ratios.index, "animal"].nunique()} animals.', '',
        'Per session, observed / expected overlap (ACRs): '
        + '; '.join(f'{row.rec_id} {row.observed_overlap:.3g} / {row.expected_overlap:.3g}'
                    for row in table.itertuples()) + '.', '',
        'Figure: figures/dlight_hotspots/ctrl_stim_up_overlap.png.',
        'Per-session results: outputs/da_hotspots/ctrl_stim_up_overlap.csv.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'ctrl_stim_up_overlap.csv'
    figure = FIGURE_ROOT / 'ctrl_stim_up_overlap.png'
    for path in (output, figure):
        if path.exists():
            raise FileExistsError(path)
    saved = pd.read_csv(OUTPUT_ROOT / 'up_fraction_ctrl_stim.csv').set_index('rec_id')
    rows = []
    for _, row in comparison.final_sessions().iterrows():
        stim_up, ctrl_up = session_calls(row)
        rows.append(overlap_row(row, stim_up, ctrl_up))
        assert np.isclose(rows[-1]['stim_up_pct'], saved.loc[row.session, 'dlight_stim_up_pct'])
        assert np.isclose(rows[-1]['ctrl_up_pct'], saved.loc[row.session, 'dlight_ctrl_up_pct'])
        print(f'{row.session}: stim Up {rows[-1]["n_stim_up"]}, observed / expected overlap '
              f'{rows[-1]["observed_overlap"]:.3g} / {rows[-1]["expected_overlap"]:.3g}', flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(output, index=False)
    paired = table.dropna(subset=['ctrl_up_stim_up_fraction', 'ctrl_other_stim_up_fraction'])
    make_figure(paired, figure)
    append_log(table, paired)


if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
