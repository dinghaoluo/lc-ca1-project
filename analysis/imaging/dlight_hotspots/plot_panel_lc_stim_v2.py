'''Created on 4 December 2026

plot paired ctrl and stimulation dLight hotspot summaries

@author: Dinghao Luo
'''
#%% imports
import sys
from pathlib import Path
repo_root=Path(__file__).resolve().parents[3]; sys.path.insert(0,str(repo_root)); sys.path.insert(0,str(repo_root/'utils'))
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.stats import wilcoxon
import project_paths as pp
OUT=pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT; FIG=pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
def star(p): return 'n.s.' if p>=.05 else '*'*(4 if p<.0001 else 3 if p<.001 else 2 if p<.01 else 1)
def main():
    f=pd.read_csv(OUT/'up_fraction_ctrl_stim.csv'); a=pd.read_csv(OUT/'amplitude_ctrl_stim_split.csv').query("group == 'ctrl_up'")
    panels=[('% Up ACRs, dLight','dLight (%)',f[['rec_id','animal','dlight_ctrl_up_pct','dlight_stim_up_pct']].rename(columns={'dlight_ctrl_up_pct':'ctrl','dlight_stim_up_pct':'stim'}))]
    for ch,label in [('dlight','dLight'),('red','red')]: panels.append((f'{label} response amplitude',f'{label} dF/F',a.query('channel == @ch')[['rec_id','animal','median_ctrl','median_stim']].rename(columns={'median_ctrl':'ctrl','median_stim':'stim'})))
    fig,axs=plt.subplots(1,3,figsize=(9,3.4))
    for ax,(_,ylabel,t) in zip(axs,panels):
        t=t.dropna(); ax.plot([0,1],t[['ctrl','stim']].to_numpy().T,color='0.75',lw=.7); ax.plot([0,1],t[['ctrl','stim']].median(),'ko-',lw=2); q=wilcoxon(t.ctrl,t.stim); ax.text(.5,1.04,star(q.pvalue),transform=ax.transAxes,ha='center'); ax.set_xticks([0,1],['ctrl','stim']); ax.set_ylabel(ylabel); ax.spines[['top','right']].set_visible(False)
    fig.tight_layout(); FIG.mkdir(parents=True,exist_ok=True); fig.savefig(FIG/'panel_lc_stim_v2.png',dpi=200,facecolor='white'); plt.close(fig)
    lines=['','## 4 December 2026: ctrl and stim panel v2','','The 40-session values use the exact trials, windows, stimulation masks and equal-number ctrl draws saved by up_fraction_ctrl_stim.py and amplitude_ctrl_stim_split.py. Up is called on dLight traces only on stim events. For amplitudes, the dLight-Up set is called on stim events and ctrl amplitudes are matched to that set by the saved equal-number ctrl draws.']
    for name,_,t in panels:
        t=t.dropna(); q=wilcoxon(t.ctrl,t.stim); lines.append(f'{name}: median ctrl={t.ctrl.median():.9g}, stim={t.stim.median():.9g}; W={q.statistic:.9g}, p={q.pvalue:.12g}; n={len(t)} sessions, n={t.animal.nunique()} animals.')
    lines += ['','Figure: figures/dlight_hotspots/panel_lc_stim_v2.png.','']; OUT.joinpath('PROGRESS.md').open('a',encoding='utf-8').write('\n'.join(lines))
if __name__=='__main__': main()
