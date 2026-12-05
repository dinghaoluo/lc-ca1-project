'''Created on 4 December 2026

plot the uncentred first-lick Up fraction

@author: Dinghao Luo
'''
#%% imports
import sys
from pathlib import Path
repo_root=Path(__file__).resolve().parents[3]; sys.path.insert(0,str(repo_root)); sys.path.insert(0,str(repo_root/'utils'))
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import rec_list
from plot_first_lick_up_fraction import recording_quintiles
import project_paths as pp
FIG=pp.DLIGHT_HOTSPOTS_FIGURE_ROOT/'first_lick_all_trials'
def main():
    rows=[]
    for name in rec_list.recDLightDbh: rows.extend(recording_quintiles(name))
    import pandas as pd
    q=pd.DataFrame(rows); q['uncentred']=q['mean_fraction_centered']+q.groupby('rec_id')['mean_fraction_centered'].transform('mean')
    g=[q[q.quintile.eq(i)] for i in range(1,6)]; x=np.array([z.median_first_lick_s.median() for z in g]); y=np.array([z.uncentred.mean() for z in g]); e=np.array([z.uncentred.sem() for z in g])
    fig,ax=plt.subplots(figsize=(5,4)); ax.errorbar(x,y,yerr=e,color='#228b22',marker='o',lw=1.5,capsize=3); ax.set(xlabel='First lick time (s)',ylabel='Up-ACR response fraction'); ax.spines[['top','right']].set_visible(False); fig.tight_layout(); FIG.mkdir(parents=True,exist_ok=True); fig.savefig(FIG/'first_lick_up_fraction_uncentred.png',dpi=200,facecolor='white'); plt.close(fig)
if __name__=='__main__': main()
