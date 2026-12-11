'''
Created on Fri Dec 11 2026

measure the stimulation response of the axon pixels of every stimulation session and compare it
across sessions with the changes in % Up and amplitude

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

from concurrent.futures import ProcessPoolExecutor

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from threadpoolctl import threadpool_limits

import compare_ctrl_stim_dlight as comparison
import imaging_utility_functions as iuf
from amplitude_ctrl_stim import stim_amplitude
from analyse_amplitude_up_other_change import LABELS
from analyse_axon_response_vs_up import EXACT_P_NOTE, spearman_test
from analyse_ctrl_window_matched import response_start
from analyse_stim_sessions_valid_acrs import rank_text, spread
from grid_response_test import align_trials, keep_aligned_trials
from plot_panel_mean_shift_v2 import star_code
from up_fraction_ctrl_stim import SESSION_ROOT, window_mean

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
PIXEL_SETS  = (('all', 'All axon pixels'), ('fig3d', 'Figure 3D mask'))
OUTCOMES    = ('up_pct_change', 'up_median_change', 'other_median_change')
# the other definition of the amplitude changes, reported beside the first
ACR_CHANGES = ('up_acr_change', 'other_acr_change')


#%% pixel sets and their traces
def pixel_masks(row, mask_path):
    # the masks the ACR traces were taken from, pooled over the grid cells
    cells = {name: np.load(mask_path / filename).any(axis=(0, 1)) for name, filename in (
        ('all_axon', 'dilated_global_axon_k=0.npy'),
        ('regressor', 'dlight_regressor_fiber_dilation_k=0.npy'),
        ('neuropil', 'fiber_neuropil_masks_dilation_k=0.npy'))}
    cells['all_dlight'] = cells['all_axon'] & np.load(mask_path / 'global_dlight_mask_enhanced.npy')

    # Figure 3D, as in roi_vs_neuropil_ri_over_time.py: responding axon ROIs within a mask of
    # dLight expression, and no session whose mask removes more than half of their pixels
    processed = Path(row.roi_path).parent
    roi_dict = np.load(row.roi_path, allow_pickle=True).item()
    responding = iuf.identify_releasing_rois(np.load(processed / f'{row.session}_pixel_RI_stim.npy'),
                                             roi_dict, alpha=0.05, min_ri=0.1)
    if responding:
        raw = iuf.build_roi_mask(responding)
        within = raw & iuf.generate_adaptive_membrane_mask(
            np.load(processed / f'{row.session}_ref_mat_ch1.npy'), visualize=0)
        if 1 - within.sum() / raw.sum() <= 0.5:
            cells['fig3d_axon'], cells['fig3d_dlight'] = raw, within
    return cells, len(roi_dict), len(responding)


def extract_means(row, masks, path):
    # one pass over both movies with the stimulation frames NaN, as for the ACR traces
    plane = Path(row.registration_plane0)
    ops = np.load(plane / 'ops.npy', allow_pickle=True).item()
    shape = (int(ops['nframes']), int(ops['Ly']), int(ops['Lx']))
    stim_mask = comparison.build_stim_mask(comparison.load_events(row.session), shape[0])
    movies = [comparison.MaskedMovie(np.memmap(plane / name, mode='r', dtype='int16', shape=shape),
                                     stim_mask) for name in ('data.bin', 'data_chan2.bin')]
    batch = comparison.TraceExtractionBatch(shape[1:])
    batch.add_fibers(path, {name: dict(zip(('ypix', 'xpix'), np.nonzero(mask)))
                            for name, mask in masks.items()})
    batch.run(*movies, batch_size=128, n_jobs=2)


def regress(row, path, folder):
    with np.load(path) as raw:
        index = {name: i for i, name in enumerate(raw['fiber_roi_ids'])}
        green, red = raw['original_dlight'], raw['red_trace']
    names = [name for name, _ in PIXEL_SETS if f'{name}_dlight' in index]
    corrected_input = np.stack([green[index[f'{name}_dlight']] - 0.2 * green[index['neuropil']]
                                for name in names])[None]
    regressor = np.repeat(green[index['regressor']][None, None], len(names), axis=1)
    red_traces = np.stack([red[index[f'{name}_axon']] for name in names])
    run_events = [onset for _, onset, _ in
                  comparison.valid_run_onsets(comparison.load_behaviour(row), green.shape[1])]
    folder.mkdir(exist_ok=True)
    comparison.single_trial_regression_parallel(
        original_green_traces=corrected_input, green_regressor_traces=regressor,
        red_regressor_traces=red_traces[None], event_frames=np.asarray(run_events, dtype=int),
        out_dir=folder, pre_frames=comparison.PRE_FRAMES, post_frames=comparison.POST_FRAMES,
        min_finite_frames=comparison.MIN_FINITE_FRAMES, n_jobs=1)
    return names, np.load(folder / 'corrected_dlight_trace.npy')[0], red_traces


#%% dF/F and responses
def dff_without_filter(trace):
    # percentile_dff_cpu without its 5 SD step, whose limit is set over all ACRs; on one pooled trace
    # the limit would come from the trace itself (check_axon_pixel_dff_filter.py measures the change)
    baseline = comparison.percentile_baseline(trace)
    finite = np.isfinite(trace)
    dff = np.where(finite, (trace - baseline) / (baseline + 1e-8), 0.0)
    dff = gaussian_filter1d(dff, sigma=1, axis=1, mode='reflect')
    dff[~finite] = np.nan
    return dff


def responses(dff, ctrl_frames, events, start):
    # both in [start, start + 30) against [-1, 0) s, from run onsets and from stimulation onsets
    aligned = keep_aligned_trials(align_trials(dff, ctrl_frames))[0]
    ctrl = np.nanmean(window_mean(aligned[:, :, start:start + 30])
                      - window_mean(aligned[:, :, 30:60]), axis=1)
    stim = stim_amplitude(dff, events.onset_frame.to_numpy(dtype=int),
                          comparison.build_stim_mask(events, dff.shape[1]), start)
    return ctrl, stim


def session_result(row):
    folder = SESSION_ROOT / row.session
    masks, n_roi, n_responding = pixel_masks(row, folder / 'masks')
    path = folder / f'{row.session}_axon_traces.npz'
    if not path.exists():
        extract_means(row, masks, path)
    names, corrected, red = regress(row, path, folder / 'axon_pixel_regression')

    labels = pd.read_parquet(folder / f'{row.session}_per_acr_trial.parquet')
    ctrl_frames = comparison.ctrl_onsets(labels)
    events = comparison.load_events(row.session)
    valid = comparison.valid_acr_mask(corrected, ctrl_frames, events.onset_frame.to_numpy(dtype=int))
    start = response_start(row)
    ctrl, stim = responses(dff_without_filter(corrected), ctrl_frames, events, start)
    red_ctrl, red_stim = responses(dff_without_filter(red), ctrl_frames, events, start)

    result = dict(rec_id=row.session, animal=row.animal, response_start=start, n_axon_roi=n_roi,
                  n_responding_roi=n_responding)
    for i, name in enumerate(names):
        values = (ctrl[i], stim[i], stim[i] - ctrl[i]) if valid[i] else (np.nan,) * 3
        result.update({f'{name}_n_pixels': int(masks[f'{name}_dlight'].sum()),
                       f'{name}_valid': bool(valid[i]), f'{name}_ctrl': values[0],
                       f'{name}_stim': values[1], f'{name}_stim_minus_ctrl': values[2],
                       f'{name}_red_stim_minus_ctrl': red_stim[i] - red_ctrl[i]})
    return result


#%% figure and report
def make_figure(table, path):
    figure, axes = plt.subplots(len(PIXEL_SETS), len(OUTCOMES), figsize=(10.5, 6.6))
    colours = {animal: f'C{i}' for i, animal in enumerate(sorted(table.animal.unique()))}
    for row, (name, label) in zip(axes, PIXEL_SETS):
        x = f'{name}_stim_minus_ctrl'
        for axis, outcome in zip(row, OUTCOMES):
            finite = table.dropna(subset=[x, outcome])
            for animal, group in finite.groupby('animal'):
                axis.scatter(group[x], group[outcome], s=18, color=colours[animal], label=animal)
            axis.text(0.5, 1.03, star_code(spearman_test(finite[x], finite[outcome])[1]),
                      transform=axis.transAxes, ha='center')
            axis.axhline(0, color='0.5', linestyle='--', linewidth=0.8)
            axis.set_xlabel(f'{label}, stim minus ctrl dF/F', fontsize=8)
            axis.set_ylabel(LABELS[outcome], fontsize=8)
            axis.spines[['top', 'right']].set_visible(False)
    axes[0, 0].legend(frameon=False, fontsize=8)
    figure.tight_layout()
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)


def append_log(table):
    lines = [
        '', '## 11 December 2026: axon-pixel stimulation strength', '',
        'ACR selection: TraceExtractionBatch.add_grid (Z:\\Jingyu\\code_mpfi_Jingyu\\dlight_imaging'
        '\\regression\\trace_extraction.py, called by compare_ctrl_stim_dlight.py with '
        'grid_free=True) takes in each 16 x 16 pixel cell of the 32 x 32 grid the axon-mask pixels '
        'that are also in the enhanced dLight mask, and gives the cell a trace only if there are '
        'at least 10 (the red, surround and neuropil signals need 10 pixels each as well). The '
        'STAR Methods draft (LC_HPC_manuscript_07312026_jc.docx) describes the cells and the '
        'dLight-expressing tdTomato pixels and gives no minimum. The axon mask is the union of the '
        'curated tdTomato ROIs in <rec>_ROI_dict.npy.', '',
        'Figure 3D mask: the STAR Methods combine the responding axon ROIs of a session into one '
        'mask (one-sample t-test p < 0.01 and a minimum RI of 0.10 across the pixels of the ROI). '
        'The analysis scripts in this repository (analysis/imaging/ROI_vs_neuropil/'
        'roi_vs_neuropil_ri_over_time.py and dLight_stim_dispersion/'
        'single_roi_binned_dilation_spatial_tau.py) use p < 0.05 and a mean RI above 0.1 over '
        'stimulations (Wilcoxon in the first, t-test in the second), keep the pixels that are also '
        'in an adaptive membrane mask of ref_mat_ch1, and skip a session that loses more than half '
        'of the ROI pixels. I found no copy of that analysis in Z:\\Jingyu\\code_mpfi_Jingyu or '
        'Z:\\Jingyu\\Code, and used identify_releasing_rois as the first script does.', '',
        'No saved trace over an axon mask exists (the saved extraction is per grid cell), so I '
        'read the registered movies data.bin and data_chan2.bin once, stimulation frames NaN, for '
        'two pixel sets: all axon pixels (axon mask and enhanced dLight mask; red over the axon '
        'mask), and the Figure 3D mask. Selecting ROIs by their stimulation response would build '
        'the strength into the pixels, so all axon pixels is the measure and the Figure 3D mask a '
        'second version of it. Red regression as for the ACRs (dLight minus 0.2 x neuropil, a fit '
        'per trial segment on the surround dLight and the red trace; surround and neuropil are the '
        'unions of the per-cell masks), dF/F with the same rolling 20th percentile and 1-frame '
        'Gaussian but without the 5 SD outlier step (what it changes on a pooled trace is in a '
        'later entry). A session\'s trace counts only if its baseline is above zero at '
        'every unique ctrl onset and stimulation onset. Strength is the stim response minus the '
        'ctrl response, each the 1 s from the first frame after the longest inclusive mask minus '
        '[-1, 0) s, from stimulation and run onsets.', '',
    ]
    for name, label in PIXEL_SETS:
        values = table[f'{name}_stim_minus_ctrl']
        lines.append(
            f'{label}: {values.count()} of {len(table)} sessions ({table.animal[values.notna()].nunique()} '
            f'animals), {spread(table[f"{name}_n_pixels"])} pixels; ctrl {spread(table[f"{name}_ctrl"])}, '
            f'stim {spread(table[f"{name}_stim"])}, stim minus ctrl {spread(values)} dF/F; red channel '
            f'stim minus ctrl {spread(table[f"{name}_red_stim_minus_ctrl"])}.')
    share = table.n_responding_roi / table.n_axon_roi
    lines.append(f'Responding ROIs per session: {spread(100 * share)}% of the axon ROIs.')
    for name, label in PIXEL_SETS:
        parts = [f'{LABELS[outcome][0].lower()}{LABELS[outcome][1:]} '
                 f'{rank_text(table, f"{name}_stim_minus_ctrl", outcome)}' for outcome in OUTCOMES]
        parts += [f'{LABELS[outcome][0].lower()}{LABELS[outcome][1:]} '
                  f'{rank_text(table, f"{name}_stim_minus_ctrl", outcome)}' for outcome in ACR_CHANGES]
        lines.append(f'Spearman across sessions, {label[0].lower()}{label[1:]} against: '
                     f'{"; ".join(parts)}.')
    rho, pvalue = spearman_test(*[table.dropna(subset=['all_stim_minus_ctrl', 'fig3d_stim_minus_ctrl'])[c]
                                  for c in ('all_stim_minus_ctrl', 'fig3d_stim_minus_ctrl')])
    lines += [
        f'The two versions against each other: rho={rho:.3g}, p={pvalue:.3g}.', '',
        'The ACRs are made of these axon pixels, so a relation between the strength and the '
        'amplitude changes is partly built in; taking the strength from one half of the '
        'stimulation events and the changes from the other would separate the two. The % Up and '
        'amplitude changes are those of stim_sessions_valid.csv (there is no '
        'amplitude_up_other_change_valid.csv, only its figure).', '',
        f'{EXACT_P_NOTE} Figure: figures/dlight_hotspots/axon_pixel_strength.png. Per session: '
        'outputs/da_hotspots/axon_pixel_strength.csv; traces: <rec>_axon_traces.npz and '
        'axon_pixel_regression in each folder of ctrl_stim_sessions.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    output = OUTPUT_ROOT / 'axon_pixel_strength.csv'
    figure = FIGURE_ROOT / 'axon_pixel_strength.png'
    for path in (output, figure):
        if path.exists():
            raise FileExistsError(path)
    valid = pd.read_csv(OUTPUT_ROOT / 'stim_sessions_valid.csv')
    sessions = comparison.final_sessions()
    sessions = sessions.loc[sessions.session.isin(valid.rec_id)]
    assert len(sessions) == len(valid)
    # about 1.5 TB of movies on the share; four sessions at a time
    with ProcessPoolExecutor(max_workers=4, initializer=threadpool_limits, initargs=(1,)) as pool:
        jobs = [pool.submit(session_result, row) for _, row in sessions.iterrows()]
        results = []
        for job in jobs:
            results.append(job.result())
            print(f'{results[-1]["rec_id"]}: strength {results[-1].get("all_stim_minus_ctrl", np.nan):.3g}',
                  flush=True)
    table = pd.DataFrame(results).merge(
        valid[['rec_id', 'up_pct_change', *OUTCOMES[1:], *ACR_CHANGES]], on='rec_id',
        validate='one_to_one')
    table.to_csv(output, index=False)
    make_figure(table, figure)
    append_log(table)


if __name__ == '__main__':
    main()
