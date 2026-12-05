'''Created on 4 December 2026

plot single-trial mean shifts for saved Up and Other ACRs

@author: Dinghao Luo
'''
#%% imports
import sys
from pathlib import Path
repo_root = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(repo_root)); sys.path.insert(0, str(repo_root / 'utils'))
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import wilcoxon
from threadpoolctl import threadpool_limits
import project_paths as pp
from plot_up_other_distributions import load_recording, event_frames, recnames, align_trials, keep_aligned_trials, trial_amplitudes
FIGURE_ROOT = pp.DLIGHT_HOTSPOTS_FIGURE_ROOT; OUTPUT_ROOT = pp.DLIGHT_HOTSPOTS_OUTPUT_ROOT
EXAMPLES = ('AC964-20250130-06', 'AC967-20250220-02', 'AC969-20250319-02')
def star(p): return 'n.s.' if p >= .05 else '*' * (4 if p < .0001 else 3 if p < .001 else 2 if p < .01 else 1)
def main():
    path = FIGURE_ROOT / 'panel_mean_shift_v2.png'; rows=[]; examples={}; values=[]
    for name in recnames:
        behaviour, profile, traces = load_recording(name); aligned, keep = keep_aligned_trials(align_trials(traces, event_frames(behaviour))); change, _, _ = trial_amplitudes(aligned); saved=profile['Up'].to_numpy(bool)
        groups=[change[g[:,None] & keep & np.isfinite(change)] for g in (saved,~saved)]; rows.append((name, *(np.nanmedian(x) for x in groups), *(np.nanstd(x,ddof=1) for x in groups))); values.extend(groups)
        if name in EXAMPLES: examples[name]=groups
    table=np.asarray([r[1:] for r in rows]); low,high=np.percentile(np.concatenate(values),[1,99]); low=np.floor(low/.05)*.05; high=np.ceil(high/.05)*.05
    fig=plt.figure(figsize=(10,3.8)); grid=fig.add_gridspec(2,3,width_ratios=(1,1,1),height_ratios=(1,1))
    for i,name in enumerate(EXAMPLES):
        ax=fig.add_subplot(grid[:,i])
        for vals,colour,label in zip(examples[name],('#228b22','0.5'),('Up','Other')):
            vals=np.sort(vals); ax.step(np.r_[low,vals,high],np.r_[0,np.arange(1,len(vals)+1)/len(vals),1],where='post',color=colour,label=label)
        ax.set(xlim=(low,high),ylim=(0,1),xlabel='dF/F change',ylabel='Cumulative fraction'); ax.spines[['top','right']].set_visible(False)
    for j,(u,o,ylabel) in enumerate(((0,1,'Median dF/F change'),(2,3,'SD of dF/F change'))):
        ax=fig.add_subplot(grid[j,2]); up,other=table[:,u],table[:,o]; ax.plot([0,1],np.c_[up,other].T,color='0.75',lw=.6); ax.plot([0,1],[np.median(up),np.median(other)],'ko-',lw=2); test=wilcoxon(up,other); ax.text(.5,1.03,star(test.pvalue),transform=ax.transAxes,ha='center'); ax.set_xticks([0,1],['Up','Other']); ax.set_ylabel(ylabel); ax.spines[['top','right']].set_visible(False)
    fig.tight_layout(); FIGURE_ROOT.mkdir(parents=True,exist_ok=True); fig.savefig(path,dpi=200,facecolor='white'); plt.close(fig)
    tests=[wilcoxon(table[:,0],table[:,1]),wilcoxon(table[:,2],table[:,3])]; n=len(rows); a=len(set(r[0].split('-')[0] for r in rows)); lines=['','## 4 December 2026: panel mean shift v2','',f'Using all valid trials and saved Up flags from {n} recordings in {a} animals.',f'Median test: W={tests[0].statistic:.9g}, p={tests[0].pvalue:.12g}; SD test: W={tests[1].statistic:.9g}, p={tests[1].pvalue:.12g}; n={n} recordings, n={a} animals.','','Figure: figures/dlight_hotspots/panel_mean_shift_v2.png.','']
    with (OUTPUT_ROOT/'PROGRESS.md').open('a',encoding='utf-8') as f:f.write('\n'.join(lines))
if __name__=='__main__':
    with threadpool_limits(limits=1): main()
