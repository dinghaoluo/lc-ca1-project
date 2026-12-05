# -*- coding: utf-8 -*-
'''Created on Fri Dec 04 18:00:00 2026

plot uncentred first-lick relationships for all trials and DA quintiles

@author: Dinghao Luo
'''
#%% imports
import sys
from functools import lru_cache
from pathlib import Path
repo_root = Path(__file__).resolve().parents[3]
if str(repo_root) not in sys.path:
    sys.path.insert(0, str(repo_root))
if str(repo_root / 'utils') not in sys.path:
    sys.path.insert(0, str(repo_root / 'utils'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import project_paths as pp
import rec_list
import plot_first_lick_up_fraction as fraction
import revise_first_lick_analyses as da
from compare_early_late_aligned import load_recording, valid_trials
from grid_response_test import quantify_grid_response
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT

#%% all-trial response fraction
def every_trial(behaviour, n):
    return {trial: np.zeros(1) for trial in range(n)}

def all_trial_fraction():
    fraction.load_recording = lru_cache(maxsize=1)(load_recording)
    rows = []
    for recname in rec_list.recDLightDbh:
        behaviour, profile, traces = load_recording(recname)
        valid, _, _, first_lick = valid_trials(behaviour)
        run = np.asarray(behaviour['run_onset_frames'], dtype=float)
        n = min(len(valid), len(run), len(first_lick))
        selected = np.flatnonzero(valid[:n] & np.isfinite(first_lick[:n]) & np.isfinite(run[:n]) & (run[:n] != -1))
        result = quantify_grid_response(traces, run[selected].astype(int), n_shuffle=1000, seed=42, return_single_trial=True)
        change = result['trial_amplitude']
        keep = result['keep']
        threshold = np.nanpercentile(result['shuffle_single_trial_amplitude'].reshape(len(profile), -1), 95, axis=1)
        effect = np.divide(change, result['pooled_std'][:, None], out=np.full(change.shape, np.nan), where=np.isfinite(result['pooled_std'][:, None]) & (result['pooled_std'][:, None] != 0))
        responding = (change > threshold[:, None]) & (effect > 0.05) & keep
        up = profile['Up'].to_numpy(bool)
        n_up = keep[up].sum(axis=0)
        fractions = np.divide(responding[up].sum(axis=0), n_up, out=np.full(len(selected), np.nan), where=n_up > 0)
        lick = first_lick[selected] / 1000
        usable = np.isfinite(lick) & np.isfinite(fractions)
        order = np.argsort(lick[usable])
        for quintile, indices in enumerate(np.array_split(order, 5), 1):
            rows.append(dict(rec_id=recname, quintile=quintile, median_first_lick_s=float(np.median(lick[usable][indices])), mean_fraction_uncentred=float(np.mean(fractions[usable][indices]))) )
    return pd.DataFrame(rows)

#%% DA response
def da_quintiles():
    da.load_recording = lru_cache(maxsize=1)(load_recording)
    rows = []
    for recname in rec_list.recDLightDbh:
        _, quintiles = da.recording_summary(recname)
        behaviour, _, _ = load_recording(recname)
        valid, _, _, first_lick = da.valid_trials(behaviour)
        run = np.asarray(behaviour['run_onset_frames'], dtype=float)
        n = min(len(valid), len(run), len(first_lick))
        selected = np.flatnonzero(valid[:n] & np.isfinite(first_lick[:n]) & np.isfinite(run[:n]) & (run[:n] != -1))
        speed = da.onset_speed(behaviour, selected)
        lick = first_lick[selected] / 1000
        usable = np.isfinite(lick) & np.isfinite(speed)
        lick_mean = np.mean(lick[usable])
        for row in quintiles:
            row['uncentred_first_lick_s'] = row['centred_first_lick_s'] + lick_mean
        rows.extend(quintiles)
    table = pd.DataFrame(rows)
    return table

#%% figures and log
def fraction_figure(table):
    groups = [table.loc[table.quintile.eq(quintile)] for quintile in range(1, 6)]
    x_values = np.asarray([group.median_first_lick_s.median() for group in groups])
    y_values = np.asarray([group.mean_fraction_uncentred.mean() for group in groups])
    errors = np.asarray([group.mean_fraction_uncentred.sem() for group in groups])
    figure, axis = plt.subplots(figsize=(5, 4))
    axis.errorbar(x_values, y_values, yerr=errors, color='#228b22', marker='o', linewidth=1.5, capsize=3)
    axis.set_xlabel('First lick time (s)')
    axis.set_ylabel('Up-ACR response fraction')
    axis.spines[['top', 'right']].set_visible(False)
    figure.tight_layout()
    path = FIGURE_ROOT / 'first_lick_all_trials' / 'first_lick_up_fraction_uncentred.png'
    path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)
    return x_values, y_values

def da_figure(table):
    grouped = table.groupby('quintile')
    x_values = grouped.median_da.median().to_numpy()
    y_values = grouped.uncentred_first_lick_s.mean().to_numpy()
    errors = grouped.uncentred_first_lick_s.sem().to_numpy()
    figure, axis = plt.subplots(figsize=(4.2, 3.5))
    axis.errorbar(x_values, y_values, yerr=errors, color='#228b22', marker='o', linewidth=1.5, capsize=3)
    axis.set_xlabel('Up-ACR mean dF/F change')
    axis.set_ylabel('First-lick time (s)')
    axis.spines[['top', 'right']].set_visible(False)
    figure.tight_layout()
    path = FIGURE_ROOT / 'first_lick_by_da_uncentred.png'
    figure.savefig(path, dpi=200, facecolor='white')
    plt.close(figure)
    return x_values, y_values

def main():
    fraction_table = all_trial_fraction()
    da_table = da_quintiles()
    fraction_curve = fraction_figure(fraction_table)
    da_curve = da_figure(da_table)
    lines = ['', '## 4 December 2026: uncentred first-lick figures correction', '', 'The earlier uncentred fraction figure was wrong because it used speed-vector trials and remained centred. The replacement uses the all-trial set from check_first_lick_short_trials.py, with quintile median first-lick times of ' + ', '.join(f'{value:.2f}' for value in fraction_curve[0]) + ' s and no recording-mean subtraction.', f'All-trial fraction figure: n={fraction_table.rec_id.nunique()} recordings, n={len(set(fraction_table.rec_id.str.split("-").str[0]))} animals.', 'The DA figure uses the same DA quintiles and trials as first_lick_by_da.png, with no recording-mean subtraction. DA quintile median values are ' + ', '.join(f'{value:.6g}' for value in da_curve[0]) + '.', f'DA figure: n={da_table.rec_id.nunique()} recordings, n={len(set(da_table.rec_id.str.split("-").str[0]))} animals.', '', 'Figures: figures/dlight_hotspots/first_lick_all_trials/first_lick_up_fraction_uncentred.png; figures/dlight_hotspots/first_lick_by_da_uncentred.png.', '']
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))

if __name__ == '__main__':
    main()
