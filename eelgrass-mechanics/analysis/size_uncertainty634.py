"""Independent cluster bootstrap for v632 intake-weighted opportunities.
Targets: original complete assay length quartiles, fixed mechanics scenario ensemble.
Assay clusters are Plant_ID prefixes, spatial clusters are site within region.
No resampling of model assumptions as if they were observations.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import t

out=Path('out634');out.mkdir(exist_ok=True)
d=pd.read_csv('combined632/assay632.csv')
assert len(d)==664 and d.prefix.nunique()==38 and (d.dry<0).sum()==56
L=d.length.to_numpy();y=d.dry.to_numpy();lc=L-L.mean()
mass=np.log(d.initial.to_numpy());mass-=mass.mean()
groups=pd.factorize(d.prefix)[0];ng=len(np.unique(groups))
B=4000;rng=np.random.default_rng(63402)
count=rng.multinomial(ng,np.full(ng,1/ng),size=B)
# Within-prefix regression equivalent to fixed-effect OLS, weighted by multiplicity.
# Bootstrap standardizes to fixed log initial mass reference and the resampled prefix mix,
# and predicts over the original length distribution, fixing the target estimand.
def fit_boot(quad):
    X=np.column_stack([lc,*([lc**2] if quad else []),mass])
    ngs=np.bincount(groups);Xg=np.stack([X[groups==g].mean(0) for g in range(ng)])
    yg=np.array([y[groups==g].mean() for g in range(ng)])
    xc=X-Xg[groups];yc=y-yg[groups]
    A=np.stack([xc[groups==g].T@xc[groups==g] for g in range(ng)])
    C=np.stack([xc[groups==g].T@yc[groups==g] for g in range(ng)])
    def fit(cnt):
        mat=np.einsum('bg,gij->bij',cnt,A);vec=cnt@C
        beta=np.linalg.solve(mat,vec[:,:,None])[:,:,0]
        mix=cnt*ngs;mix=mix/mix.sum(1)[:,None]
        intercept=np.sum(mix*(yg[None,:]-beta@Xg.T),axis=1)
        target=X.copy();target[:,-1]=0
        return intercept[:,None]+beta@target.T,beta
    p,b=fit(np.ones((1,ng)))
    pb,bb=fit(count)
    # Replay reference model by independent dummy-coded OLS.
    cat=pd.get_dummies(d.prefix,drop_first=True,dtype=float).to_numpy()
    x=np.column_stack([np.ones(len(L)),X,cat])
    coef=np.linalg.lstsq(x,y,rcond=None)[0]
    xp=x.copy();xp[:,-cat.shape[1]-1]=0;xp[:,-cat.shape[1]:]=cat.mean(0)
    assert np.allclose(p[0],xp@coef,atol=1e-9)
    return p[0],pb,b[0],bb
p,pb,b,bb=fit_boot(True)
pl,plb,bl,blb=fit_boot(False)
z=[]
for sc in range(4):
    f=[np.load(f'panels/size632-{sc}-{j}/size632.npz') for j in range(4)]
    idx=np.concatenate([x['indices'] for x in f]);order=np.argsort(idx)
    assert np.array_equal(idx[order],np.arange(178))
    z.append({k:np.concatenate([x[k] for x in f])[order] for k in ['ids','region','site','cumulative','ok','clean']})
sizes=f[0]['sizes'];region=z[0]['region'];site=z[0]['site']
assert all(np.array_equal(v['ids'],z[0]['ids']) and np.array_equal(v['region'],region) and np.array_equal(v['site'],site) for v in z)
good=np.logical_and.reduce([v['ok'].all(1) for v in z]);clean=good&np.logical_and.reduce([v['clean'] for v in z])
quart=d.quartile.to_numpy()
def q(a):return np.quantile(a,[.025,.5,.975]).tolist()
def summarize(g):
    # Ratios undefined or uninformative when small-quartile increment is nonpositive.
    good_den=g[:,0]>1e-10
    return {'q1':q(g[:,0]),'q4':q(g[:,3]),'difference_q4_minus_q1':q(g[:,3]-g[:,0]),
            'probability_q4_gt_q1':float(np.mean(g[:,3]>g[:,0])),
            'probability_both_positive':float(np.mean((g[:,[0,3]]>1e-10).all(1))),
            'denominator_nonpositive_fraction':float(np.mean(~good_den)),
            'ratio_q4_q1_positive_denominator':q(g[good_den,3]/g[good_den,0]) if good_den.any() else None}
def interp(a):
    return np.stack([np.interp(L,sizes,v) for v in a.reshape(-1,len(sizes))]).reshape(*a.shape[:-1],len(L))
def quarter(a):
    return np.stack([a[...,quart==j].mean(-1) for j in range(1,5)],axis=-1)
results={'n_boot':B,'seed':63402,'assay_clusters':ng,'complete_n':len(d),
         'quadratic_slope_at_mean':float(b[0]),'quad_slope_bootstrap':q(bb[:,0]),
         'linear_slope':float(bl[0]),'linear_slope_bootstrap':q(blb[:,0]),
         'quartile_adjusted_intake':quarter(p).tolist(),
         'quartile_intake_bootstrap':np.quantile(quarter(pb),[.025,.5,.975],axis=0).tolist(),
         'records':[]}
def mechanics(mask,delta,boot_counts):
    H=[];Hboot=[];site_counts={}
    for r in np.unique(region[mask]):
        m=mask&(region==r);v=delta[m];st=site[m];u=np.unique(st);n=len(u)
        site_counts[str(r)]=int(n)
        # Equal weight to transects within each resampled region, equal regions overall.
        sums=np.stack([v[st==s].sum(0) for s in u]);ns=np.array([(st==s).sum() for s in u])
        H.append(sums.sum(0)/ns.sum())
        cnt=boot_counts[str(r)]
        Hboot.append(np.einsum('bg,gk->bk',cnt,sums.mean((1,2)))/(cnt@ns)[:,None])
    return np.mean(H,axis=0),np.mean(Hboot,axis=0),site_counts
for subset,mask in [('all',good),('clean',clean)]:
    boot_counts={str(r):rng.multinomial(len(np.unique(site[mask&(region==r)])),
                        np.full(len(np.unique(site[mask&(region==r)])),1/len(np.unique(site[mask&(region==r)]))),size=B)
                 for r in np.unique(region[mask])}
    for sc in range(2):
        delta=z[2*sc]['cumulative']-z[2*sc+1]['cumulative']
        H,Hb,ns=mechanics(mask,delta,boot_counts)
        ih=interp(H);h=ih.mean((0,1));hb=interp(Hb)
        point=quarter(h*p);settings=quarter(ih*p).reshape(-1,4)
        spatial=quarter(hb*p);feed=quarter(h*pb);both=quarter(hb*pb);bothlin=quarter(hb*plb)
        rec={'subset':subset,'forcing':sc,'n_transects':int(mask.sum()),'site_counts':ns,
             'point_adjusted':point.tolist(),'point_linear':quarter(h*pl).tolist(),'point_raw':quarter(h*y).tolist(),
             'mechanical_settings_count':len(settings),'settings_q1_range':[float(settings[:,0].min()),float(settings[:,0].max())],
             'settings_q4_range':[float(settings[:,3].min()),float(settings[:,3].max())],
             'settings_both_positive':int((settings[:,[0,3]]>1e-10).all(1).sum()),
             'settings_q4_gt_q1':int((settings[:,3]>settings[:,0]+1e-10).sum()),
             'settings_ratios_positive_denominator_range':([float((settings[settings[:,0]>1e-10,3]/settings[settings[:,0]>1e-10,0]).min()),float((settings[settings[:,0]>1e-10,3]/settings[settings[:,0]>1e-10,0]).max())] if (settings[:,0]>1e-10).any() else None),
             'feeding_only':summarize(feed),'spatial_only':summarize(spatial),'joint':summarize(both),'joint_linear':summarize(bothlin)}
        results['records'].append(rec)
        print('R634_SIZE',json.dumps(rec,allow_nan=False),flush=True)
        if subset=='all' and sc==1:
            assert np.allclose(point,[.0365,.0471,.0528,.0617],atol=.00008),point
            strong=(both,feed,spatial,point)
(out/'size_uncertainty634.json').write_text(json.dumps(results,indent=2,allow_nan=False))
both,feed,spatial,point=strong
fig,ax=plt.subplots(1,2,figsize=(7.4,3.4),layout='constrained')
for j,x in enumerate([feed,spatial,both]):
    lo,med,hi=np.quantile(x,[.025,.5,.975],axis=0);off=(j-1)*.12
    ax[0].errorbar(np.arange(1,5)+off,med,yerr=[med-lo,hi-med],marker='o',ls='none',capsize=3,label=['Feeding','Spatial','Joint'][j])
ax[0].plot(np.arange(1,5),point,'k--',lw=.9,label='v632 point');ax[0].set(xlabel='Fixed assay length quartile',ylabel='Intake-weighted gain (index)',xticks=[1,2,3,4]);ax[0].legend(frameon=False,fontsize=8)
ratio=both[both[:,0]>1e-10,3]/both[both[:,0]>1e-10,0]
ax[1].hist(ratio,bins=50,color='#63948c');ax[1].axvline(1,color='grey',lw=.8);ax[1].axvline(point[3]/point[0],color='#a44c2b',lw=1.6)
ax[1].set(xlabel='Q4/Q1 gain (positive Q1)',ylabel='Joint bootstrap draws')
for a in ax:a.spines[['top','right']].set_visible(False)
fig.savefig(out/'size_uncertainty634.svg');plt.close(fig)
