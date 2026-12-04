#!/usr/bin/env python3
"""297: matched-support heat-window decomposition and forward validation.
Exploratory after 295/296. No daily heatwave, direct resistance or recovery claim.
"""
import collections as C,importlib.util,itertools,json
from pathlib import Path
import numpy as np
import pandas as pd
sp=importlib.util.spec_from_file_location('m295',Path(__file__).with_name('295_species_environment_response.py'));m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('heat_window_decomposition');O.mkdir(exist_ok=True)
PAIRS=[a+'-'+b for a,b in itertools.combinations(m.TAXA,2)]
def getwindows(seg,yr,mo,an):
    idx=yr*12+mo-1
    q=[]
    for i in range(idx-6,idx):
        y,z=divmod(i,12);v=an.get((seg,y,z+1),{})
        if not all(k in v for k in ('temperature','salinity','turbidity')):return None
        q.append(v)
    return dict(early=max(v['temperature'] for v in q[:3]),recent=max(v['temperature'] for v in q[3:]),
       fresh3=max(-v['salinity'] for v in q[3:]),turbid3=float(np.mean([v['turbidity'] for v in q[3:]])),
       early_mean=float(np.mean([v['temperature'] for v in q[:3]])),recent_mean=float(np.mean([v['temperature'] for v in q[3:]])))
def cohort(tr,an,tol=.10,season=45,omit=()):
    d=m.matched(tr,an,tol,season,6,omit)
    assert len(d)>0
    q=[getwindows(r.bay,r.year,r.month,an) for r in d.itertuples()]
    assert all(x is not None for x in q)
    d=pd.concat([d.reset_index(drop=True),pd.DataFrame(q)],axis=1)
    assert np.allclose(d.heat,np.maximum(d.early,d.recent))
    return d
def aggregate(d):
    return d.groupby(['bay','year','month'],as_index=False).mean(numeric_only=True).groupby(['bay','year'],as_index=False).mean(numeric_only=True)
def support(d):
    q=d.groupby('bay').year.nunique()
    bays=q[q>=5].index.tolist()
    f=aggregate(d[d.bay.isin(bays)])
    z={'matched_rows':len(d),'bay_counts':{str(k):int(v) for k,v in q.items()},'used_bay_years':len(f),'used_years':int(f.year.nunique()),'used_bays':len(bays)}
    if len(bays)<3 or len(f)<30 or f.year.nunique()<12:return None,z|{'status':'insufficient_support'}
    return f,z|{'status':'eligible'}
def fitdesign(f,heatcols,other=('fresh','turbid')):
    # All heat columns left in original standardized monthly-anomaly units.
    # Compare coefficients per unit on a common physical-anomaly scale, not arm SD.
    A=f[m.CTRL+list(other)].to_numpy(float);s=A.std(0);A=(A-A.mean(0))[:,s>1e-10]/s[s>1e-10]
    cat=pd.get_dummies(f.bay,dtype=float).to_numpy()[:,1:]
    Z=np.column_stack([np.ones(len(f)),cat,A]);E=f[list(heatcols)].to_numpy(float)
    E=E-E.mean(0);X=np.column_stack([Z,E]);rank=np.linalg.matrix_rank(X)
    if len(f)-rank<12 or np.linalg.matrix_rank(E-Z@np.linalg.pinv(Z)@E)<len(heatcols):return None
    return Z,E,X
def estimate(f,cols,other=('fresh','turbid')):
    a=fitdesign(f,cols,other)
    if a is None:return {'status':'insufficient_rank'}
    Z,E,X=a;y=f.signed.to_numpy(float);b=(np.linalg.pinv(X)@y)[-len(cols):]
    return {'status':'estimated','slopes':dict(zip(cols,b.tolist())),'rms':float(np.sqrt(np.mean((y-X@np.linalg.pinv(X)@y)**2))),'rank':int(np.linalg.matrix_rank(X))}
def globaltest(parts,kind):
    # Common synchronized sign reference, pair-specific nuisance.
    # Test joint heat null or joint equality of early and recent slopes.
    if len(parts)!=3:return {'status':'incomplete_family'}
    blocks=sorted({int(b) for f,Z,E,X in parts.values() for b in (f.year.to_numpy(int)-1998)//3})
    if len(blocks)<6:return {'status':'insufficient_blocks'}
    signs=np.array(list(itertools.product((-1.,1.),repeat=len(blocks))))
    obs=[];draws=[];labels=[]
    for pair,(f,Z,E,X) in parts.items():
        y=f.signed.to_numpy(float);inv=np.linalg.pinv(X);H=inv[-2:];beta=H@y
        if kind=='heat':
            W=Z;L=np.eye(2);lab=['early','recent']
        else:
            W=np.column_stack([Z,E.sum(1)]);L=np.array([[1.,-1.]]);lab=['early_minus_recent']
        r=y-W@np.linalg.pinv(W)@y
        S=signs[:,np.searchsorted(blocks,(f.year.to_numpy(int)-1998)//3)]
        obs.extend((L@beta).tolist());draws.append((S*r[None,:])@H.T@L.T);labels.extend([pair+':'+x for x in lab])
    d=np.column_stack(draws);a=np.array(obs);scale=np.sqrt(np.mean(d*d,axis=0))
    if min(scale)<1e-12:return {'status':'degenerate_reference'}
    t=np.abs(a/scale);ref=np.max(np.abs(d/scale),axis=1);p=(1+np.count_nonzero(ref>=t.max()-1e-12))/(len(ref)+1)
    return {'status':'estimated','calendar_blocks':len(blocks),'draws':len(ref),'global_p':float(p),'coefficients':dict(zip(labels,a.tolist())),
      'global_null_max_adjusted_p':dict(zip(labels,[(1+int(np.count_nonzero(ref>=x-1e-12)))/(len(ref)+1) for x in t]))}
def forecast(f,heatcols):
    # Forward predictions with fixed ridge penalty; held target years >=1 year
    # strictly beyond latest training outcome. No data-dependent hyperparameter.
    cols=m.CTRL+['fresh','turbid']+list(heatcols)
    pred=[]
    for yr in sorted(f.year.unique()):
        tr=f[f.year<yr];te=f[f.year==yr]
        if len(tr)<25 or tr.year.nunique()<10 or tr.bay.nunique()<3:continue
        te=te[te.bay.isin(tr.bay.unique())]
        if not len(te):continue
        a=tr[cols].to_numpy(float);b=te[cols].to_numpy(float)
        mu=a.mean(0);sd=a.std(0);sd[sd<1e-10]=1.
        a=(a-mu)/sd;b=(b-mu)/sd
        cats=sorted(tr.bay.unique())[1:]
        X=np.column_stack([np.ones(len(tr)),np.array([[r==x for x in cats] for r in tr.bay],float),a])
        Y=np.column_stack([np.ones(len(te)),np.array([[r==x for x in cats] for r in te.bay],float),b])
        pen=np.eye(X.shape[1]);pen[0,0]=0
        beta=np.linalg.solve(X.T@X+pen,X.T@tr.signed.to_numpy(float))
        for r,v in zip(te.itertuples(),Y@beta):pred.append((str(r.bay),int(r.year),float(r.signed),float(v)))
    return pred
def predsummary(f):
    arms={'base':(), 'max6':('heat',),'recent':('recent',),'split':('early','recent')}
    pr={k:forecast(f,c) for k,c in arms.items()}
    key=[x[:3] for x in pr['base']]
    assert all([x[:3] for x in v]==key for v in pr.values())
    if not key:return {'status':'no_forward_support'}
    y=np.array([x[2] for x in key]);years=np.array([x[1] for x in key]);o={}
    err={k:(np.array([x[3] for x in v])-y)**2 for k,v in pr.items()}
    for k,e in err.items():
        yy={str(int(t)):float(e[years==t].mean()) for t in np.unique(years)}
        o[k]={'mean_year_mse':float(np.mean(list(yy.values()))),'year_mse':yy,'wins_vs_base':int(sum(e[years==t].mean()<err['base'][years==t].mean()-1e-12 for t in np.unique(years)))}
    return {'status':'estimated','rows':len(key),'years':len(np.unique(years)),'year_range':[int(years.min()),int(years.max())],'arms':o,
      'split_vs_max6_skill_pct':float(100*(o['max6']['mean_year_mse']-o['split']['mean_year_mse'])/o['max6']['mean_year_mse']) if o['max6']['mean_year_mse']>0 else None}
def panel(d):
    parts={};pairs={}
    for p in PAIRS:
        f,a=support(d[d.pair==p])
        if f is None:pairs[p]=a;continue
        models={'max6_controls6':estimate(f,['heat']),'recent_controls6':estimate(f,['recent']),
                'recent_controls3':estimate(f,['recent'],('fresh3','turbid3')),
                'split_controls6':estimate(f,['early','recent']),
                'split_mean_controls6':estimate(f,['early_mean','recent_mean'])}
        fit=fitdesign(f,['early','recent'])
        if fit is not None:
            Z,E,X=fit;parts[p]=(f,Z,E,X)
            res=E-Z@np.linalg.pinv(Z)@E
            corr=float(np.corrcoef(res.T)[0,1])
            loo={}
            for bay in sorted(f.bay.unique()):
                z=estimate(f[f.bay!=bay],['early','recent'])
                loo[str(bay)]=z
            a|={'residual_heat_correlation':corr,'leave_bay_out_split':loo}
        pairs[p]=a|{'models':models,'forward':predsummary(f)}
    return {'matched_rows':len(d),'pairs':pairs,'global_heat':globaltest(parts,'heat'),'global_lag_difference':globaltest(parts,'lag')}
def main():
    tr,a=m.source();an,b=m.monthly();d=cohort(tr,an);assert len(d)==331
    out={'main':panel(d)}
    # Preserve the same complete 6-month source cohort for all models in each panel.
    for k,args in [('freq5',(.05,45,())),('season90',(.10,90,())),('omit2016_17',(.10,45,(2016,2017)))]:
        out[k]=panel(cohort(tr,an,*args))
    data={'audit':{'seagrass':a,'water_quality':b},'panels':out,'limits':['Exploratory after sign reversal in 295 and global null in 296. Identical complete 6-month support within each pair/panel; nonoverlapping 3-month maxima; same earlier-year monthly climatology. Max6 is maximum of two windows per survey, not sum. Original 295 standardization differs; slopes here per raw unit of monthly standardized anomaly summary, not per across-unit SD.','Same covariates and bay-year aggregation as 295, heat models with common 6-month fresh/turbid controls; 3-month fresh/turbid controls diagnostic. Joint heat test and equal-lag-slope test use synchronized 3-year restricted-residual sign reference, not exact ecological inference. All three pairs required. No claim of individual corrected significance under partial alternatives.','Forward ridge models use only earlier target years, training-set preprocessing and fixed penalty 1. Identical scored support, equal target-year MSE; not an independent external dataset or true forecast of future environmental conditions (exposures observed before target survey). Covariates are retrospective measured exposure, not forecast weather.','Coarse bay-month anomalies and annual species changes cannot separate acute damage, recovery or demographic mechanisms. Different taxa, sites, observation error and seasonal confounding remain. No main or manuscript changes.']}
    (O/'results.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    print('HEAT_WINDOW_JSON '+json.dumps(data,allow_nan=False),flush=True)
if __name__=='__main__':main()
