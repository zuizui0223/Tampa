"""Conditional sensitivity to reassignment of observed diet pairs among fixed mechanics."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

out=Path('out634');out.mkdir(exist_ok=True)
f=[np.load(f'panels/shard492-{i}/keep492.npz') for i in range(12)]
z=f[0];sp=z['names'].astype(str);region=z['region']
assert all(np.array_equal(x['ids'],z['ids']) and np.array_equal(x['names'],z['names']) for x in f)
d=pd.read_csv('results/amphipods356.csv',index_col=0).loc[sp]
good=np.stack([x['ok'].all(1) for x in f]).all(0)
clean=good & np.stack([x['clean'] for x in f]).all(0)
w=np.stack([x['weekly'] for x in f]).reshape(12,178,36,11)
assert np.isfinite(w[:,good]).all()
# Identical role weighting and site/region balance to v495.
W=d[['best_epi','best_eel']].to_numpy(float);W/=W.sum(0)
assert (W[:,0]>0).all() and (W[:,1]>0).sum()==4
ell=d.length_mm.to_numpy(float);contrast=W[:,0]-W[:,1]
N=50000;rng=np.random.default_rng(63401)
perm=np.argsort(rng.random((N,len(sp))),axis=1)
Wp=W[perm];wc=Wp[:,:,0]-Wp[:,:,1]
size_contrast=wc@ell
ord_w=np.argsort(contrast,kind='stable')
def sorted_assignment(x, reverse=False):
    a=np.empty(len(sp),int);a[np.argsort(x,kind='stable')]=ord_w[::-1] if reverse else ord_w
    return a
size_lo=sorted_assignment(ell,True);size_hi=sorted_assignment(ell)
# 1 pp is a descriptive near-parity threshold, not a biological equivalence margin.
def q(x):return np.quantile(x,[.025,.5,.975]).tolist()
def balance(mask):
    return np.mean([w[:,mask&(region==r)].mean(1) for r in np.unique(region[mask])],axis=0)
def scenario(mask):
    a=balance(mask)
    return 100*(a[::3]-a[2::3]) # forcing, assumption, species; percentage points
results={'grid':z['grid'].tolist(),'n_permutations':N,'seed':63401,'species':sp.tolist(),'length_mm':ell.tolist(),
         'weights':W.tolist(),'records':[]}
strong=None
for subset,mask in [('all',good),('clean',clean)]+[(str(r),good&(region==r)) for r in np.unique(region)]:
    G=scenario(mask)
    for sc,setting in enumerate(G):
        g=setting.mean(0);obs=g@W;wperm=np.einsum('nkr,k->nr',Wp,g)
        diff=wperm[:,0]-wperm[:,1];od=obs[0]-obs[1]
        # Exact extrema over all 11! joint pair assignments by rearrangement inequality.
        lo=sorted_assignment(g,True);hi=sorted_assignment(g)
        def at(a):
            v=g@W[a];return {'gains':v.tolist(),'difference':float(v[0]-v[1]),
                            'length_difference_mm':float(contrast[a]@ell),
                            'assigned_diet_taxa':sp[a].tolist()}
        # Condition on randomized allocation, not population inference or a p-value.
        rec={'subset':subset,'n':int(mask.sum()),'forcing':sc,'observed':obs.tolist(),
            'observed_difference':float(od),'species_gains':g.tolist(),
            'assumptions_observed_difference_quantile':q(setting@contrast),
            'exact_min':at(lo),'exact_max':at(hi),'size_sorted_min':at(size_lo),'size_sorted_max':at(size_hi),
            'permutation_difference_quantile':q(diff),
            'permutation_abs_le_observed':float(np.mean(abs(diff)<=abs(od)+1e-12)),
            'permutation_near_parity_1pp':float(np.mean(abs(diff)<=1)),
            'permutation_abs_gt2pp':float(np.mean(abs(diff)>2)),
            'permutation_both_positive':float(np.mean((wperm>1e-10).all(1))),
            'permutation_opposite_sign':float(np.mean(wperm[:,0]*wperm[:,1]<-1e-10)),
            'size_difference_observed_mm':float(contrast@ell),
            'size_diff_role_gain_corr':float(np.corrcoef(size_contrast,diff)[0,1]) if diff.std()>1e-10 else None,
            'size_gain_corr':float(np.corrcoef(ell,g)[0,1]) if g.std()>1e-10 else None,
            'species_positive':int((g>1e-10).sum())}
        # Bin by association between diet roles and body size, preserving pair magnitudes.
        edges=np.quantile(size_contrast,[0,.2,.4,.6,.8,1]);rec['size_association_bins']=[]
        for j in range(5):
            take=(size_contrast>=edges[j]) & ((size_contrast<edges[j+1]) if j<4 else (size_contrast<=edges[j+1]))
            rec['size_association_bins'].append({'size_diff_range_mm':[float(edges[j]),float(edges[j+1])],
                                               'n':int(take.sum()),'difference_quantile':q(diff[take])})
        # Exact attainable range separately within each mechanical setting (not repeated draws).
        mins=np.sort(setting,axis=1)@np.sort(contrast)[::-1]
        maxs=np.sort(setting,axis=1)@np.sort(contrast)
        rec['assumption_exact_difference_extrema_range']=[float(mins.min()),float(maxs.max())]
        rec['assumptions_all_species_positive']=int((setting>1e-10).all(1).sum())
        rec['assumptions_all_species_nonnegative']=int((setting>=-1e-10).all(1).sum())
        rec['mechanical_settings']=[]
        for j,gj in enumerate(setting):
            op=gj@W;v=np.einsum('nkr,k->nr',Wp,gj);di=v[:,0]-v[:,1]
            rec['mechanical_settings'].append({'index':j,'grid':z['grid'][j//2].tolist(),'posture_index':j%2,
                'observed':op.tolist(),'exact_diff_min':float(mins[j]),'exact_diff_max':float(maxs[j]),
                'species_gain_minmax':[float(gj.min()),float(gj.max())],
                'perm_both_positive':float(np.mean((v>1e-10).all(1))),
                'perm_opposite_sign':float(np.mean(v[:,0]*v[:,1]<-1e-10)),
                'perm_abs_gt2pp':float(np.mean(abs(di)>2)),
                'perm_near_parity':float(np.mean(abs(di)<=1))})
        results['records'].append(rec)
        if subset=='all' and sc==3:
            strong=(g,obs,diff,wperm,rec)
assert strong and np.allclose(strong[1],[6.46284,6.41578],atol=0.00002),strong
(out/'diet_selectivity634.json').write_text(json.dumps(results,indent=2,allow_nan=False))
g,obs,diff,wperm,rec=strong
pd.DataFrame({'species':sp,'length_mm':ell,'gain_pp':g,'epi_weight':W[:,0],'eel_weight':W[:,1]}).to_csv(out/'species634.csv',index=False)
fig,ax=plt.subplots(1,3,figsize=(12.2,3.6),layout='constrained')
ax[0].scatter(ell,g,c=contrast,cmap='coolwarm',edgecolor='#333333',s=45)
for i in [int(np.argmin(g)),int(np.argmax(g)),int(np.argmin(contrast))]:
    s=sp[i];ax[0].annotate(s.split()[0][0]+'. '+s.split()[-1],(ell[i],g[i]),fontsize=7,xytext=(3,4),textcoords='offset points')
ax[0].set(xlabel='Species body length (mm)',ylabel='Flexible − stiff (pp)',title='A  Fixed mechanical gain')
ax[1].hist(diff,bins=50,color='#5d9690');ax[1].axvline(rec['observed_difference'],color='#a44c2b',lw=2,label='Observed pairing')
ax[1].axvspan(-1,1,color='grey',alpha=.13,label='Within 1 pp');ax[1].set(xlabel='Epiphyte − tissue gain (pp)',ylabel='Randomized assignments',title='B  Diet-pair reassignment');ax[1].legend(frameon=False,fontsize=8)
ax[2].hexbin(size_contrast,diff,gridsize=25,mincnt=1,bins='log',cmap='Blues',linewidths=0)
ax[2].scatter(rec['size_difference_observed_mm'],rec['observed_difference'],s=55,color='#a44c2b',label='Observed')
ax[2].axhline(0,color='grey',lw=.7);ax[2].set(xlabel='Diet-weighted length difference (mm)',ylabel='Epiphyte − tissue gain (pp)',title='C  Body-size association')
for a in ax:a.spines[['top','right']].set_visible(False)
fig.savefig(out/'diet_selectivity634.svg');plt.close(fig)
# Store compact, reviewable tables alongside full JSON.
rows=[]
summary=json.loads(json.dumps(results,allow_nan=False))
for r in summary['records']:
    for x in r.pop('mechanical_settings'):
        rows.append({'subset':r['subset'],'forcing':r['forcing'],'n':r['n'],**x})
pd.DataFrame(rows).to_csv(out/'diet_settings634.csv',index=False)
(out/'diet_summary634.json').write_text(json.dumps(summary,separators=(',',':'),allow_nan=False)+'\n')
for rec in results['records']:
    if rec['subset'] in ('all','clean'):print('R634_DIET',json.dumps({k:v for k,v in rec.items() if k not in ('species_gains','size_association_bins','mechanical_settings')},allow_nan=False),flush=True)
