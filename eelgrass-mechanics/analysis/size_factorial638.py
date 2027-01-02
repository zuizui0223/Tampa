"""Paired factorial attribution of v632 intake-weighted opportunities.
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

out=Path('out638');out.mkdir(exist_ok=True)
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
for sc in range(8):
    f=[np.load(f'panels/size632-{sc}-{j}/size632.npz') for j in range(4)]
    assert all(np.array_equal(x['sizes'],f[0]['sizes']) and np.array_equal(x['grid'],f[0]['grid']) for x in f)
    if sc==0: fixed_sizes=f[0]['sizes']; fixed_grid=f[0]['grid']
    assert np.array_equal(f[0]['sizes'],fixed_sizes) and np.array_equal(f[0]['grid'],fixed_grid)
    idx=np.concatenate([x['indices'] for x in f]);order=np.argsort(idx)
    assert np.array_equal(idx[order],np.arange(178))
    z.append({k:np.concatenate([x[k] for x in f])[order] for k in ['ids','region','site','cumulative','ok','clean']})
sizes=f[0]['sizes'];region=z[0]['region'];site=z[0]['site']
assert all(np.array_equal(v['ids'],z[0]['ids']) and np.array_equal(v['region'],region) and np.array_equal(v['site'],site) for v in z)
good=np.logical_and.reduce([v['ok'].all(1) for v in z]);clean=good&np.logical_and.reduce([v['clean'] for v in z])
old_good=np.logical_and.reduce([v['ok'].all(1) for v in z[:4]])
old_clean=old_good&np.logical_and.reduce([v['clean'] for v in z[:4]])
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
# Arrange the eight solves in a 2x2 table, preserving original scenario IDs.
# Within each cell, G = flexible-minus-stiff difference. Current is an aligned
# +0.04 m/s offset; the high-wave treatment multiplies wave velocity by 1.5.
arms={'reference_no_current':(0,1),'reference_current':(4,5),
      'strong_no_current':(6,7),'strong_current':(2,3)}
contrasts={'current_at_reference':[-1,1,0,0],'current_at_strong':[0,0,-1,1],
           'wave_without_current':[-1,0,1,0],'wave_with_current':[0,-1,0,1],
           'current_average':[-.5,.5,-.5,.5],'wave_average':[-.5,-.5,.5,.5],
           'wave_current_interaction':[1,-1,-1,1]}
deltas=[z[a]['cumulative']-z[b]['cumulative'] for a,b in arms.values()]
def balanced(delta,mask):
    return np.mean([delta[mask&(region==r)].mean(0) for r in np.unique(region[mask])],axis=0)
def point(mask,delta):
    return quarter(interp(balanced(delta,mask)).mean((0,1))*p)
# Replay published values on the original diagonal, before redefining its support.
assert old_good.sum()==178 and old_clean.sum()==81,(old_good.sum(),old_clean.sum())
replay=point(old_good,deltas[3])
assert np.allclose(replay,[.0365,.0471,.0528,.0617],atol=.00008),replay
assert np.isclose(point(old_clean,deltas[3])[3]/point(old_clean,deltas[3])[0],1.78,atol=.02)
results.update(design={'arms':arms,'wave_velocity_multipliers':[1,1.5],
    'aligned_current_mps':[0,.04],'flexibility_multipliers':[.5,2.],
    'metric':'mean cumulative retention opportunity x standardized total no-choice intake; not realized eelgrass grazing',
    'original_run':53249074351,'new_arms_only':True,'units':'intake-weighted opportunity index',
    'original_diagonal_replay':replay.tolist(),'original_clean_n':int(old_clean.sum()),
    'regional_weighting':'equal region, equal transect within region; paired site-within-region bootstrap',
    'mechanical_settings':'18 strength parameter pairs x 2 body postures; fixed sensitivity ensemble, not replicates',
    'n_each_arm_good':[int(v['ok'].all(1).sum()) for v in z],
    'n_each_arm_clean':[int(v['clean'].sum()) for v in z],
    'assay_size_quartile_mean_mm':quarter(L).tolist()}, contrasts=[])
def summarize_delta(draw):
    # For signed factorial contrasts, ratios have no meaningful denominator.
    return {'quartiles_ci95':np.quantile(draw,[.025,.5,.975],axis=0).T.tolist(),
            'size_amplification_ci95':q(draw[:,3]-draw[:,0]),
            'probability_size_amplification_positive':float(np.mean(draw[:,3]>draw[:,0])),
            'probability_quartile_gain_positive':np.mean(draw>0,axis=0).tolist()}
def region_count(mask):
    return {str(r):int((mask&(region==r)).sum()) for r in np.unique(region)}
for subset,mask in [('all_common',good),('clean_common',clean)]:
    if subset=='all_common':
        assert mask.any() and len(np.unique(region[mask]))==len(np.unique(region)),(subset,region_count(mask))
    if not mask.any():
        results['design']['clean_common_unavailable']=True
        continue
    boot_counts={str(r):rng.multinomial(len(np.unique(site[mask&(region==r)])),
                 np.full(len(np.unique(site[mask&(region==r)])),1/len(np.unique(site[mask&(region==r)]))),size=B)
                 for r in np.unique(region[mask])}
    pts=[];boots=[];sets=[];hpts=[]
    for arm,delta in zip(arms,deltas):
        H,Hb,ns=mechanics(mask,delta,boot_counts)
        ih=interp(H);h=ih.mean((0,1));hb=interp(Hb)
        pp=quarter(h*p);pboot=quarter(hb*pb);ss=quarter(ih*p).reshape(-1,4)
        hold=quarter(h)
        pts.append(pp);boots.append(pboot);sets.append(ss);hpts.append(hold)
        rec={'subset':subset,'arm':arm,'n_transects':int(mask.sum()),'region_n':region_count(mask),
             'site_counts':ns,'point_adjusted':pp.tolist(),'point_linear':quarter(h*pl).tolist(),
             'point_raw':quarter(h*y).tolist(),'holding_gain':hold.tolist(),
             'point_size_amplification':float(pp[3]-pp[0]),
             'joint':summarize(pboot),'joint_absolute':summarize_delta(pboot),
             'joint_linear':summarize_delta(quarter(hb*plb)),
             'settings_q4_gt_q1':int((ss[:,3]>ss[:,0]+1e-10).sum()),
             'settings_both_positive':int((ss[:,[0,3]]>1e-10).all(1).sum()),
             'settings_total':len(ss),
             'region_point_adjusted':{str(r):point(mask&(region==r),delta).tolist() for r in np.unique(region[mask])}}
        results['records'].append(rec)
        print('R638_ARM',json.dumps(rec,allow_nan=False),flush=True)
    pts=np.stack(pts);boots=np.stack(boots);sets=np.stack(sets);hpts=np.stack(hpts)
    for name,coef in contrasts.items():
        c=np.array(coef);pp=c@pts;bb=np.einsum('i,ibq->bq',c,boots);ss=np.einsum('i,isq->sq',c,sets)
        rec={'subset':subset,'contrast':name,'weights':coef,'point_adjusted':pp.tolist(),
             'point_holding_gain':(c@hpts).tolist(),'point_size_amplification':float(pp[3]-pp[0]),
             'joint':summarize_delta(bb),'settings_positive_by_quartile':(ss>1e-10).sum(0).tolist(),
             'settings_size_amplification_positive':int((ss[:,3]-ss[:,0]>1e-10).sum()),
             'settings_total':len(ss),
             'region_point_adjusted':{str(r):(c@np.stack([point(mask&(region==r),delta) for delta in deltas])).tolist() for r in np.unique(region[mask])}}
        results['contrasts'].append(rec)
        print('R638_CONTRAST',json.dumps(rec,allow_nan=False),flush=True)
(out/'size_factorial638.json').write_text(json.dumps(results,indent=2,allow_nan=False))
tab=[]
for x in results['records']:
    for j,key in [(0,'q1'),(3,'q4')]:
        lo,med,hi=x['joint'][key]
        tab.append({'subset':x['subset'],'arm':x['arm'],'quartile':j+1,'point':x['point_adjusted'][j],'lo':lo,'median':med,'hi':hi,'n':x['n_transects']})
pd.DataFrame(tab).to_csv(out/'size_factorial638.csv',index=False)
fig,ax=plt.subplots(1,2,figsize=(9,3.8),sharey=True,layout='constrained')
for a,subset in zip(ax,['all_common','clean_common']):
    rr=[x for x in results['records'] if x['subset']==subset]
    if not rr:
        a.text(.5,.5,'No common clean support',transform=a.transAxes,ha='center');a.set_axis_off();continue
    for i,lab in enumerate(['No added current','Added current']):
        for j,quartile in enumerate(['Q1 (smallest)','Q4 (largest)']):
            k=[i,i+2];key=['q1','q4'][j]
            v=[rr[t]['point_adjusted'][j*3] for t in k]
            lo,md,hi=np.array([rr[t]['joint'][key] for t in k]).T
            xs=np.arange(2)+.12*(i-.5)+.035*(j-.5)
            col=['#227a73','#b2643c'][j]
            a.plot(xs,v,marker=['o','s'][i],color=col,ls=['--','-'][i],lw=1.4,label=f'{lab}, {quartile}')
            a.vlines(xs,lo,hi,color=col,lw=.8)
    a.axhline(0,color='grey',lw=.8)
    a.set(xticks=[0,1],xticklabels=['Reference waves','1.5x wave velocity'],title=f"{subset.replace('_',' ')} (n={rr[0]['n_transects']})")
    a.spines[['top','right']].set_visible(False)
ax[0].set_ylabel('Intake-weighted flexibility gain (index)')
(ax[1] if ax[1].has_data() else ax[0]).legend(frameon=False,fontsize=7,loc='best')
fig.savefig(out/'size_factorial638.svg')
