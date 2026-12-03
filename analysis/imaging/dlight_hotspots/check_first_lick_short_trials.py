'''
Created on Thu Dec 3 2026

check the first-lick quintile analyses with trials shorter than 4 s included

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

import project_paths as pp
import rec_list

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from threadpoolctl import threadpool_limits

import analyse_first_lick_pattern_similarity as similarity
import plot_first_lick_pattern_matrix as matrix
import plot_first_lick_up_fraction as fraction
from compare_early_late_aligned import load_recording, speed_vectors

OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
RERUN_ROOT  = OUTPUT_ROOT / 'first_lick_all_trials'
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT / 'first_lick_all_trials'
MODULES     = (similarity, matrix, fraction)
CONDITIONS  = ('speed-vector trials', 'all trials')
CHECKED     = ('n_usable_trials', 'n_pattern_acr', 'correlation_slope',
               *(f'correlation_distance_{distance}' for distance in similarity.DISTANCES))


#%% trial sets
def every_trial(behaviour, n):
    # the three scripts only ask whether a trial has a 0 to 4 s speed vector, so handing
    # every trial a value lifts that filter and changes nothing else
    return {trial: np.zeros(1) for trial in range(n)}


def recording_results(recname):
    results = {}
    for condition, vectors in zip(CONDITIONS, (speed_vectors, every_trial)):
        for module in MODULES:
            module.speed_vectors = vectors
        patterns, times = matrix.recording_patterns(recname)
        results[condition] = dict(similarity=similarity.recording_summary(recname),
                                  matrices=patterns, times=times,
                                  fraction=fraction.recording_quintiles(recname))
    return results


#%% report
def fraction_curve(rows):
    grouped = rows.groupby('quintile')
    return (grouped.median_first_lick_s.median().to_numpy(),
            grouped.mean_fraction_centered.mean().to_numpy(),
            grouped.mean_fraction_centered.sem().to_numpy())


def append_log(tables, quintiles, pooled, times):
    first = tables[CONDITIONS[0]]
    counts = [int(tables[c].loc[tables[c].group.eq('up'), 'n_usable_trials'].sum())
              for c in CONDITIONS]
    lines = [
        '', '## 3 December 2026: first-lick quintile analyses with the short trials', '',
        f'The pattern similarity, Up response fraction and pattern matrix scripts required a '
        f'0 to 4 s speed vector on every trial without otherwise using it, which removed the '
        f'trials shorter than 4 s. I ran their own functions twice on the same '
        f'{first.rec_id.nunique()} recordings from {first.animal.nunique()} animals, once as '
        f'they were and once with that requirement lifted; the first pass reproduces the saved '
        f'similarity table. Trials with a first lick and a kept Up ACR: {counts[0]} with the '
        f'speed vector, {counts[1]} in all.', '',
    ]
    for group, label in similarity.GROUPS:
        for distance in similarity.DISTANCES:
            parts = []
            for condition in CONDITIONS:
                table = tables[condition]
                values = table.loc[table.group.eq(group), f'correlation_distance_{distance}']
                low, median, high = similarity.median_iqr(values)
                parts.append(f'{condition} median={median:.4g}, IQR [{low:.4g}, {high:.4g}], '
                             f'n={values.notna().sum()} recordings')
            lines.append(f'{label}, pattern correlation at distance {distance}: '
                         f'{"; ".join(parts)}.')
        parts = []
        for condition in CONDITIONS:
            table = tables[condition]
            slopes = table.loc[table.group.eq(group)].dropna(subset=['correlation_slope'])
            low, median, high = similarity.median_iqr(slopes.correlation_slope)
            test = wilcoxon(slopes.correlation_slope, alternative='two-sided')
            parts.append(f'{condition} median={median:.4g}, IQR [{low:.4g}, {high:.4g}], '
                         f'W={test.statistic:.9g}, p={test.pvalue:.6g}, n={len(slopes)} '
                         f'recordings, n={slopes.animal.nunique()} animals')
        lines.append(f'{label}, correlation slope, two-sided Wilcoxon against 0: '
                     f'{"; ".join(parts)}.')
    lines.append('')
    for condition in CONDITIONS:
        rows = quintiles.loc[quintiles.condition.eq(condition)]
        cells = '; '.join(f'{x:.2f} s: {y:+.4f} +/- {error:.4f}'
                          for x, y, error in zip(*fraction_curve(rows)))
        lines.append(f'Up response fraction, {condition}, by first-lick quintile (median first '
                     f'lick: centred fraction, mean +/- SEM across {rows.rec_id.nunique()} '
                     f'recordings): {cells}.')
    lines.append('')
    for condition in CONDITIONS:
        cells = '; '.join(
            f'{label} ' + ', '.join(f'{np.diagonal(pooled[condition][group], d).mean():.4f}'
                                    for d in similarity.DISTANCES)
            for group, label in matrix.GROUPS)
        lines.append(f'Pattern matrix, {condition}: quintile median first licks '
                     f'{", ".join(f"{time:.2f}" for time in times[condition])} s; mean of the '
                     f'recording-averaged correlations at distances 1 to 4, {cells}.')
    lines += [
        '', 'All-trial figures: figures/dlight_hotspots/first_lick_all_trials/.',
        'Tables: outputs/da_hotspots/first_lick_all_trials/.', '',
    ]
    with (OUTPUT_ROOT / 'PROGRESS.md').open('a', encoding='utf-8') as stream:
        stream.write('\n'.join(lines))
    print('\n'.join(lines), flush=True)


#%% run
def main():
    paths = [RERUN_ROOT / name for name in
             ('pattern_similarity.csv', 'up_fraction_quintiles.csv', 'pattern_matrices.csv')]
    for path in paths:
        if path.exists():
            raise FileExistsError(path)
    saved = pd.read_csv(OUTPUT_ROOT / 'first_lick_pattern_similarity.csv')
    saved = saved.set_index(['rec_id', 'group'])

    load = lru_cache(maxsize=1)(load_recording)
    for module in MODULES:
        module.load_recording = load

    results = {}
    for recname in rec_list.recDLightDbh:
        results[recname] = recording_results(recname)
        before, after = (results[recname][c]['similarity'] for c in CONDITIONS)
        for row in before:
            expected = saved.loc[(recname, row['group'])]
            assert all(np.isclose(row[key], expected[key], equal_nan=True) for key in CHECKED)
        print(f'{recname}: usable trials {before[0]["n_usable_trials"]} with the speed vector, '
              f'{after[0]["n_usable_trials"]} in all', flush=True)

    tables = {c: pd.DataFrame([row for r in results.values() for row in r[c]['similarity']])
              for c in CONDITIONS}
    quintiles = pd.DataFrame([dict(row, condition=c) for c in CONDITIONS
                              for r in results.values() for row in r[c]['fraction']])
    pooled = {c: {group: np.nanmean([r[c]['matrices'][group] for r in results.values()], axis=0)
                  for group, _ in matrix.GROUPS}
              for c in CONDITIONS}
    times = {c: np.nanmedian([r[c]['times'] for r in results.values()], axis=0)
             for c in CONDITIONS}

    RERUN_ROOT.mkdir(parents=True, exist_ok=True)
    tables['all trials'].to_csv(paths[0], index=False)
    quintiles.to_csv(paths[1], index=False)
    pd.DataFrame([dict(condition=c, group=group, quintile_a=a + 1, quintile_b=b + 1,
                       correlation=pooled[c][group][a, b])
                  for c in CONDITIONS for group, _ in matrix.GROUPS
                  for a in range(5) for b in range(a + 1, 5)]).to_csv(paths[2], index=False)

    # the figures are the scripts' own, written to a folder beside the originals
    pp.DLIGHT_HOTSPOTS_FIGURE_ROOT = FIGURE_ROOT
    similarity.make_figure(tables['all trials'])
    matrix.make_figure(pooled['all trials'], times['all trials'])
    fraction.FIGURE_ROOT = FIGURE_ROOT
    fraction.recording_quintiles = lambda recname: results[recname]['all trials']['fraction']
    fraction.main()

    append_log(tables, quintiles, pooled, times)


if __name__ == '__main__':
    with threadpool_limits(limits=1):
        main()
