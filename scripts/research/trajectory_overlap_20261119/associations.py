"""Compare held-out outcomes with frozen released DPT, weighting donors equally."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import binomtest, false_discovery_control, spearmanr

root=Path(__file__).resolve().parents[3]
out=root/'output/trajectory14_20261119'
out.mkdir(parents=True, exist_ok=True)
release=root/'data/development/component-v2-cell-overlap-20261119'
ref=out
coords=pd.read_csv(ref/'diffusion_coordinates.csv')
old=pd.read_csv(out.parent/'trajectory_heldout_20261119/objects.csv')
markers=old.loc[:,'CD31':].columns.tolist()
regions=pd.read_csv(release/'object_overlap.csv')
fields=list(regions.filter(regex=r'^(core|peri)_crossed_frac_').columns)
frame=coords[['islet_id','pseudotime_oriented','total_cells_peri']].merge(old.drop(columns='dpt'),on='islet_id',validate='one_to_one').merge(regions,on='islet_id',validate='one_to_one',suffixes=('','_new'))
assert len(frame)==1398 and len(fields)==6 and len(markers)==31
assert (frame.total_cells_core==frame.n_core).all() and (frame.total_cells_peri==frame.n_peri_new).all()
metadata=json.loads((ref/'provenance.json').read_text())
assert len(metadata['features'])==14 and not any('crossed_frac' in c for c in metadata['features'])
frame.to_csv(out/'analyzed_objects.csv',index=False)
rows=[]
for cohort, sub in [('all',frame),('beta_present',frame[frame['n_core_Beta cell']>0])]:
    for outcome in fields+['area_um2']+markers:
        for donor,g in sub.groupby('case_id'):
            g=g.dropna(subset=['pseudotime_oriented',outcome,'area_um2'])
            if len(g)<5 or min(g.pseudotime_oriented.nunique(),g[outcome].nunique())<2: continue
            rho=spearmanr(g.pseudotime_oriented,g[outcome]).statistic
            rows.append((cohort,outcome,'unadjusted',donor,g.donor_status.iloc[0],len(g),rho))
            if outcome=='area_um2': continue
            rank=g[['area_um2','pseudotime_oriented',outcome]].rank()
            x=np.column_stack([np.ones(len(g)),rank.area_um2])
            y=rank.iloc[:,1:].to_numpy()
            z=y-x@np.linalg.lstsq(x,y,rcond=None)[0]
            if np.all(z.std(axis=0)>1e-8):
                rows.append((cohort,outcome,'area_adjusted',donor,g.donor_status.iloc[0],len(g),np.corrcoef(z.T)[0,1]))
by=pd.DataFrame(rows,columns=['cohort','outcome','model','donor','status','objects','rho'])
by.to_csv(out/'donor_correlations.csv',index=False)
results=[]
for (cohort,outcome,model),g in by.groupby(['cohort','outcome','model']):
    pos=int((g.rho>0).sum())
    neg=int((g.rho<0).sum())
    results.append(dict(cohort=cohort,outcome=outcome,model=model,family='overlap' if outcome in fields else 'area' if outcome=='area_um2' else 'protein',donors=len(g),positive=pos,negative=neg,median_rho=g.rho.median(),p=binomtest(pos,pos+neg).pvalue if pos+neg else 1.))
res=pd.DataFrame(results)
res['q']=res.groupby(['cohort','model','family']).p.transform(lambda x:false_discovery_control(x))
res.to_csv(out/'results.csv',index=False)
primary=res.query("cohort=='all' and model=='unadjusted'")
print(primary.query("family=='overlap' or outcome in ['area_um2','INS','CD8a','CD45']").to_string(index=False))
fig,ax=plt.subplots(figsize=(8,4.5))
for i,name in enumerate(fields):
    g=by.query("cohort=='all' and model=='unadjusted' and outcome==@name")
    for j,(status,color) in enumerate([('ND','#32739a'),('Aab+','#cc8628'),('T1D','#9c446f')]):
        v=g[g.status==status].rho
        ax.scatter(v,i+(j-1)*.16+np.linspace(-.05,.05,len(v)),s=22,color=color,label=status if i==0 else None)
    ax.plot(g.rho.median(),i,'k|',markersize=15)
ax.axvline(0,color='0.65',lw=.8)
ax.set_yticks(range(6),[v.replace('_crossed_frac_',' · ').replace('vessel','blood vessel') for v in fields])
ax.invert_yaxis()
ax.set(xlabel='Within-donor Spearman correlation with released pseudotime',title='Mean cell overlap with segmented structures')
ax.legend(loc='upper center',bbox_to_anchor=(.5,-.15),ncol=3,frameon=False)
fig.tight_layout()
fig.savefig(out/'overlap_by_donor.png',dpi=180,bbox_inches='tight')
