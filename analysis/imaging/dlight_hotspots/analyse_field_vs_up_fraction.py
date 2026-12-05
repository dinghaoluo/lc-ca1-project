'''Created on 4 December 2026

analyse whole-field dLight response against stimulation Up fraction

@author: Dinghao Luo
'''
#%% imports
import sys
from pathlib import Path
repo_root=Path(__file__).resolve().parents[3]; sys.path.insert(0,str(repo_root)); sys.path.insert(0,str(repo_root/'utils'))
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.stats import spearmanr
import project_paths as pp
OUT=pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT; FIG=pp.DLIGHT_HOTSPOTS_FIGURE_ROOT
def main():
    u=pd.read_csv(OUT/'up_fraction_ctrl_stim.csv'); root=pp.HPC_DLIGHT_LC_OPTO_STEM/'all_sessions'; field=[]
    for rec in u.rec_id:
        p=root/rec/'processed_data'/f'{rec}_wholefield_dFF_stim.npy'; field.append(np.nanmean(np.load(p)))
    u['field']=field; q=spearmanr(u.field,u.dlight_stim_up_pct); fig,ax=plt.subplots(figsize=(5,4));
    for animal,g in u.groupby('animal'): ax.scatter(g.field,g.dlight_stim_up_pct,label=animal)
    ax.set(xlabel='Whole-field dLight response to stimulation (dF/F)',ylabel='Stim % Up ACRs'); ax.legend(frameon=False); ax.spines[['top','right']].set_visible(False); fig.tight_layout(); FIG.mkdir(parents=True,exist_ok=True); fig.savefig(FIG/'field_vs_up_fraction.png',dpi=200,facecolor='white'); plt.close(fig)
    lines=['','## 4 December 2026: whole-field response versus stimulation Up fraction','',f'Whole-field response is the mean of each saved {root.name}/<session>/processed_data/<session>_wholefield_dFF_stim.npy array, the per-session quantity saved by hpc_dlight_lc_opto_extract.py. Spearman rho={q.statistic:.9g}, p={q.pvalue:.12g}; n={len(u)} sessions, n={u.animal.nunique()} animals.','','Figure: figures/dlight_hotspots/field_vs_up_fraction.png.','']; OUT.joinpath('PROGRESS.md').open('a',encoding='utf-8').write('\n'.join(lines))
if __name__=='__main__': main()
