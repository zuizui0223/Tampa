#!/usr/bin/env python3
"""295: species differential responses to independently observed water quality.
Matched co-sampled species, prior complete-month exposures, bay-year inference.
Exploratory, not causal resistance/recovery. No selected positive-only screen.
"""
import collections as C,datetime as D,importlib.util,itertools,json,math
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).parent
def mod(name,path):
    s=importlib.util.spec_from_file_location(name,ROOT/path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
tb=mod('tb295','05_community_compensation.py')
wq=mod('wq295','02_water_quality_screen.py')
O=Path('species_environment_response');O.mkdir(exist_ok=True)
MAP={'Old Tampa Bay':'OTB','Middle Tampa Bay':'MTB','Lower Tampa Bay':'LTB','Hillsborough Bay':'HB'}
TAXA=['Halodule','Syringodium','Thalassia']
ENV=['heat','fresh','turbid']
R=3999
def source():
    raw={k:tb.fetch(tb.FILES[k]) for k in ('event','occurrence')}
    cand,children,c2p=tb.parse_event(raw['event']);_,occ=tb.parse_occurrence(raw['occurrence'],c2p)
    assert len(cand)==1497
    gr=C.defaultdict(list)
    for pid,p in cand.items():
        ids=children[pid];assert len(ids)==len(set(ids))
        n=len(ids);f={k:sum(bool(occ[x].get(k,[])) for x in ids)/n for k in TAXA}
        gr[(p['node_id'],p['year'])].append(dict(p,n=n,f=f))
    assert len(gr)==1480
    by=C.defaultdict(list)
    for (node,y),z in gr.items():
        if len(z)==1:by[node].append(z[0])
    transitions=[]
    for node,z in sorted(by.items()):
        z=sorted(z,key=lambda a:a['year'])
        for a,b in zip(z,z[1:]):
            if b['year']!=a['year']+1 or b['water_body']!=a['water_body'] or b['water_body'] not in MAP or min(a['n'],b['n'])<10:continue
            da,db=map(D.date.fromisoformat,[a['date'],b['date']])
            dd=abs((D.date(2000,da.month,da.day)-D.date(2000,db.month,db.day)).days)
            dd=min(dd,366-dd)
            if dd>90:continue
            transitions.append((a,b,da,db,dd))
    return transitions,{'visits':len(cand),'annual_units':len(gr),'single_visit_units':sum(len(z) for z in by.values()),'adjacent_single_visit_ge10_season90_mapped':len(transitions)}
def monthly():
    raw,audit=wq.load_selected(wq.fetch())
    # Reject impossible physical values, not outcome-dependent filtering.
    limits={'temperature':(0,45),'salinity':(0,55),'turbidity':(0,1000)}
    rejected={}
    for k,(lo,hi) in limits.items():
        bad=raw[k].notna() & ~raw[k].between(lo,hi)
        rejected[k]=int(bad.sum());raw.loc[bad,k]=np.nan
    df=wq.aggregate_monthly(raw)
    mp={}
    for r in df.itertuples(index=False):
        seg,yr,mo=str(r.segment),int(r.year),int(r.month)
        d={k:float(getattr(r,k)) for k in limits}
        if seg=='MTB':
            for k in limits:
                if getattr(r,k+'_mtb_weight_fraction')<.95:d[k]=np.nan
        if np.isfinite(d['turbidity']):d['turbidity']=math.log1p(d['turbidity'])
        mp[(seg,yr,mo)]=d
    # Prior-year monthly climatology: only earlier years at same calendar month.
    anomalies={};support=C.Counter()
    for (seg,yr,mo),v in sorted(mp.items()):
        q={}
        for k,x in v.items():
            hist=[mp[(seg,y,mo)][k] for y in range(1997,yr) if (seg,y,mo) in mp and np.isfinite(mp[(seg,y,mo)][k])]
            if len(hist)<5 or not np.isfinite(x) or np.std(hist,ddof=1)<1e-8:continue
            q[k]=(x-float(np.mean(hist)))/float(np.std(hist,ddof=1))
            support[k]+=1
        anomalies[(seg,yr,mo)]=q
    return anomalies,{'parser':audit,'physical_rejections':rejected,'monthly_rows':len(df),'anomaly_support':dict(support),'water_quality_commit':wq.WQ_COMMIT,'water_quality_blob':wq.WQ_BLOB}
def exposures(seg,da,db,an,window=6):
    # Complete months strictly after source survey month, strictly before target month.
    idx=db.year*12+db.month-1
    q=[]
    for i in range(idx-window,idx):
        yr,mo=divmod(i,12);mo+=1
        if (yr,mo)<=(da.year,da.month):return None
        z=an.get((seg,yr,mo),{})
        if any(k not in z for k in ('temperature','salinity','turbidity')):return None
        q.append(z)
    return dict(heat=max(x['temperature'] for x in q),fresh=max(-x['salinity'] for x in q),turbid=float(np.mean([x['turbidity'] for x in q])))
def matched(tr,an,tol,season,window,omit):
    led=[]
    for a,b,da,db,dd in tr:
        if dd>season or b['year'] in omit:continue
        seg=MAP[b['water_body']];e=exposures(seg,da,db,an,window)
        if e is None:continue
        for x,y in itertools.combinations(TAXA,2):
            u,v=a['f'][x],a['f'][y]
            if not 0<u<1 or not 0<v<1 or abs(u-v)>tol+1e-12:continue
            dx=b['f'][x]-u;dy=b['f'][y]-v
            ang=2*math.pi*(db.month-1)/12
            led.append(dict(pair=x+'-'+y,node=a['node_id'],bay=seg,year=b['year'],month=db.month,
              source_diff=u-v,source_mean=(u+v)/2,sin_month=math.sin(ang),cos_month=math.cos(ang),
              log_source_n=math.log(a['n']),log_target_n=math.log(b['n']),season_gap=dd,
              signed=dx-dy,gain=max(dx,0)-max(dy,0),loss=max(-dx,0)-max(-dy,0),**e))
    return pd.DataFrame(led)
CTRL=['source_diff','source_mean','sin_month','cos_month','log_source_n','log_target_n','season_gap','year']
def matrix(df):
    # Average node-year contrast per exposure unit then to bay-year.
    # Equal observed bay-year weight; no replicate node inference.
    x=df.groupby(['bay','year','month'],as_index=False).mean(numeric_only=True)
    d=x.groupby(['bay','year'],as_index=False).mean(numeric_only=True)
    # Source controls, survey timing/effort, long-term linear trend, bay fixed effect.
    A=d[CTRL].to_numpy(float);A=A-A.mean(0);scale=A.std(0);A=A[:,scale>1e-10]/scale[scale>1e-10]
    cats=pd.get_dummies(d.bay,dtype=float).to_numpy()[:,1:]
    Z=np.column_stack([np.ones(len(d)),cats,A])
    E=d[ENV].to_numpy(float);E=E-E.mean(0);sd=E.std(0)
    if min(sd)<1e-8:return None
    E/=sd
    return d,Z,E,sd
def fit(df,endpoint,permutation=True):
    if len(df)==0:return {'status':'no_support'}
    d=df.groupby(['bay','year'],as_index=False).mean(numeric_only=True)
    counts=d.groupby('bay').size()
    # Fixed support gate. Need >=3 well-supported bays, >=12 years, >=30 units.
    bays=counts[counts>=5].index.tolist()
    use=df[df.bay.isin(bays)].copy()
    audit={'node_pair_year_rows':len(df),'eligible_node_pair_year_rows':len(use),'bay_years':len(d),'bays':{str(k):int(v) for k,v in counts.items()},'distinct_years':int(d.year.nunique())}
    if len(bays)<3 or len(use)==0:return audit|{'status':'insufficient_bays'}
    built=matrix(use)
    if built is None:return audit|{'status':'constant_exposure'}
    d,Z,E,sd=built;N=len(d)
    if N<30 or d.year.nunique()<12:return audit|{'status':'insufficient_years_or_units','used_bay_years':N}
    X=np.column_stack([Z,E]);rank=np.linalg.matrix_rank(X)
    if N-rank<12 or np.linalg.matrix_rank(E-Z@np.linalg.pinv(Z)@E)<3:return audit|{'status':'insufficient_residual_rank','rank':int(rank),'used_bay_years':N}
    y=d[endpoint].to_numpy(float);inv=np.linalg.pinv(X);beta=(inv@y)[-3:];e=y-X@inv@y
    # Standardized exposure; slopes in fraction units per 1 across-unit SD.
    # Wild restricted residual reference, synchronized by 3-year calendar blocks
    # across bays. Model-based diagnostic; no assertion blocks independent.
    result=audit|{'status':'estimated','used_bay_years':N,'used_bays':len(bays),'used_years':int(d.year.nunique()),'rank':int(rank),'raw_exposure_sd':sd.tolist(),'coefficients':dict(zip(ENV,beta.tolist())),'residual_rms':float(np.sqrt(np.mean(e*e)))}
    if permutation:
        blocks=(d.year.to_numpy(int)-1998)//3;u=np.unique(blocks);result['calendar_blocks']=len(u)
        if len(u)<6:return result|{'status':'insufficient_calendar_blocks'}
        # enumerate signs when feasible, otherwise Monte Carlo; two-sided based
        # on absolute coefficient under restricted null. Uses synchronized signs.
        if len(u)<=12:sign=np.array(list(itertools.product((-1.,1.),repeat=len(u))))
        else:sign=np.random.default_rng(295).choice([-1.,1.],size=(R,len(u)))
        S=sign[:,np.searchsorted(u,blocks)]
        pp={}
        for j,k in enumerate(ENV):
            X0=np.delete(X,X.shape[1]-3+j,axis=1);f=X0@np.linalg.pinv(X0)@y;r=y-f
            b=(f[None,:]+S*r[None,:])@inv[-3+j]
            pp[k]=float((1+np.count_nonzero(np.abs(b)>=abs(beta[j])-1e-12))/(len(b)+1))
        result['conditional_wild_p']=pp;result['reference_draws']=len(S)
        # Leave-one-bay contrast without formal p. Keep >=2 bays and sufficient residual dof.
        loo={}
        for bay in bays:
            q=matrix(use[use.bay!=bay])
            if q is None:continue
            f,A,B,_=q;L=np.column_stack([A,B])
            if len(f)-np.linalg.matrix_rank(L)<8 or np.linalg.matrix_rank(B-A@np.linalg.pinv(A)@B)<3:continue
            # Convert coefficient to same original exposure SD.
            b=np.linalg.pinv(L)@f[endpoint].to_numpy(float)
            loo[bay]=dict(zip(ENV,(b[-3:]*sd/q[3]).tolist()))
        result['leave_bay_out']=loo
    return result
def bh(records):
    vals=[(p,e,k,float(q)) for p,es in records.items() for e,z in es.items() if z.get('status')=='estimated' for k,q in z.get('conditional_wild_p',{}).items()]
    vals.sort(key=lambda x:x[-1]);r=1
    for i in range(len(vals)-1,-1,-1):
        p,e,k,q=vals[i];r=min(r,q*len(vals)/(i+1));records[p][e].setdefault('bh_family',{})[k]=float(r)
    return len(vals)
def main():
    tr,a=source();an,b=monthly();out={}
    specs={'main':(.10,45,6,()),'freq5':(.05,45,6,()),'exact':(0.,45,6,()),'season90':(.10,90,6,()),'window3':(.10,45,3,()),'exclude2016_17':(.10,45,6,(2016,2017))}
    for lab,args in specs.items():
        d=matched(tr,an,*args);records={}
        for x,y in itertools.combinations(TAXA,2):
            key=x+'-'+y;z=d[d.pair==key] if len(d) else d
            records[key]={e:fit(z,e) for e in ('signed','gain','loss')}
        out[lab]={'spec':args,'matched_rows':len(d),'tests':records,'bh_family_size':bh(records)}
        print('STRESS_PANEL '+lab+' '+json.dumps(out[lab],allow_nan=False),flush=True)
    data={'audit':{'seagrass':a,'water_quality':b},'panels':out,'limits':['Exposure is bay-level monthly water quality, not plant-level temperature, salinity or light; prior climatology at same bay/calendar month uses >=5 earlier years. Last 6 complete months strictly between source and target surveys; all three metrics complete; 3 month sensitivity. Heat=max standardized temperature anomaly; fresh=max negative salinity anomaly; turbid=mean standardized log1p turbidity anomaly. No daily heatwave or fresh pulse measurement.','Compare signed and gross gain/loss differences for all three co-detected taxa pairs, not selected winners. Both source species positive and unsaturated, source frequencies within 10pp, same station-year and >=10 points in both years, source/target season <=45 days. Exact and 5pp sensitivity. Observed frequencies not latent density. No known disturbance or causal resistance/recovery endpoint.','Aggregate by bay-year-month and then bay-year to avoid point-level replication. Require >=3 bays with >=5 units, >=30 units, >=12 years, >=12 residual df, >=6 3-year calendar blocks. Regression includes all three exposures, bay effects, linear time, source-frequency and timing/effort controls. Restricted wild residual sign reference synchronized across bays by fixed 3-year blocks; conditional model-based diagnostic, not proof of independent blocks. BH across estimable 3 pairs x 3 responses x 3 exposures per panel; panels overlap. No selection of a favorable window as primary. No protected manuscript changes.']}
    (O/'results.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    print('STRESS_JSON '+json.dumps(data,allow_nan=False),flush=True)
if __name__=='__main__':main()
