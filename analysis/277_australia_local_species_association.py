#!/usr/bin/env python3
"""Spatial association only, NOT temporal compensation or causal interaction.
Reuse the strict source-sample eligibility of analysis/276. Conditional independent
placement of each species column within exact panel, source, month-year, local grid.
IMOS attribution and CC BY-NC 4.0; aggregates only.
"""
import collections as C, importlib.util, itertools, math, json
from pathlib import Path
import numpy as np
p=Path(__file__).with_name('276_australia_point_turnover.py')
spec=importlib.util.spec_from_file_location('m276',p);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
OUT=Path('australia_spatial');OUT.mkdir(exist_ok=True)
def summarize(v):
    # sums of observed and fixed-margin expected co-occurrences, denominator
    # counts distinct points within strata, not independent replicates.
    a=np.asarray(v,float);n=a[:,0].sum()
    return {'strata':len(v),'point_stratum_rows':int(n),'observed_joint':int(a[:,1].sum()),'expected_joint':float(a[:,2].sum()),'excess_joint_per_100':float(100*(a[:,1]-a[:,2]).sum()/n),'observed_joint_over_expected':float(a[:,1].sum()/a[:,2].sum())}
def panel(visits,degree,offset):
    d=C.defaultdict(list)
    for (src,x,y,yr,mo),p,s in visits:
        # all strata share source, calendar month-year, explicit panel and local spatial cell
        d[(src,yr,mo,p,math.floor(x/degree+offset),math.floor(y/degree+offset))].append((x,y,s))
    led=C.defaultdict(list);by_block=C.defaultdict(list);nstrata=0;point_rows=0;allrows=0;multi=[]
    for (src,yr,mo,p,gx,gy),v in d.items():
        n=len(v)
        if n<20:continue
        assert len({(x,y) for x,y,s in v})==n
        X=np.array([[i in s for i in p] for x,y,s in v],dtype=np.int32)
        k=X.sum(0);f=k/n
        if sum((k>0)&(k<n))<2:continue
        nstrata+=1;point_rows+=n
        row=X.sum(1);empty=float(np.prod(1-f));single=float(sum(f[i]*np.prod(np.delete(1-f,i)) for i in range(len(p))))
        multi.append((src,n,int((row==0).sum()),n*empty,int((row>=2).sum()),n*(1-empty-single)))
        joint=X.T@X
        # Each pair requires sufficient support for all four expected cells, before outcome.
        block=(math.floor(np.mean([x for x,y,s in v])),math.floor(np.mean([y for x,y,s in v])))
        for i,j in itertools.combinations(range(len(p)),2):
            e=float(k[i]*k[j]/n)
            if min(e,k[i]-e,k[j]-e,n-k[i]-k[j]+e)<2:continue
            pair=(p[i],p[j]);r=(n,int(joint[i,j]),e)
            led[(pair,src)].append(r);by_block[(pair,src,block)].append(r);allrows+=n
    pairs=C.defaultdict(dict)
    for (pair,src),v in led.items():
        s=summarize(v); blocks=[summarize(z)['excess_joint_per_100'] for (pa,so,b),z in by_block.items() if pa==pair and so==src]
        s['one_degree_blocks']=len(blocks);s['equal_block_excess_joint_per_100']=float(np.mean(blocks))
        if len(blocks)>=5:
            rng=np.random.default_rng(20261201);a=np.array(blocks);b=a[rng.integers(len(a),size=(10000,len(a)))].mean(1)
            s['conditional_block_bootstrap95']=np.quantile(b,[.025,.975]).tolist()
        pairs[str(pair)][src]=s
    result={}
    for pair,ss in pairs.items():
        # Strict source support for recurrence; source names may share provider/geography.
        eligible={k:v for k,v in ss.items() if v['one_degree_blocks']>=3 and v['strata']>=5}
        vals=[v['equal_block_excess_joint_per_100'] for v in eligible.values()]
        result[pair]={'all_sources':ss,'eligible_sources':len(vals),'same_sign_positive':sum(x>0 for x in vals),'same_sign_negative':sum(x<0 for x in vals),'equal_eligible_source_excess':float(np.mean(vals)) if vals else None}
    M=C.defaultdict(list)
    for r in multi:M[r[0]].append(r[1:])
    mm={}
    for src,v in M.items():
        a=np.array(v);n,oe,ee,om,em=a.sum(0)
        mm[src]={'strata':len(v),'points':int(n),'observed_empty':int(oe),'expected_empty':float(ee),'observed_multi':int(om),'expected_multi':float(em),'empty_excess_per_100':float(100*(oe-ee)/n),'multi_excess_per_100':float(100*(om-em)/n)}
    return {'degree':degree,'offset':offset,'strata':nstrata,'point_rows':point_rows,'pair_point_rows_reused':allrows,'pair_results':result,'empty_and_mixed':mm}
def selftest():
    v=[(('A',150+i*.00001,-20.,2000,1),(1,2),(1,2) if i<10 else ()) for i in range(20)]
    o=panel(v,.1,0);s=o['pair_results']['(1, 2)']['all_sources']['A']
    assert s['observed_joint']==10 and s['expected_joint']==5 and s['excess_joint_per_100']==25
if __name__=='__main__':
    selftest();d=m.acquire();v,a=m.audit_clean(d);del d
    o={'source_audit':a,'panels':{k:panel(v,*args) for k,args in {'primary_0.1deg':(.1,0),'fine_0.02deg':(.02,0),'broad_0.25deg':(.25,0),'shifted_0.1deg':(.1,.5)}.items()},'limits':['No pooling across distinct date, provider dataset or explicit species assessment panel. Exact-point observed association only. The fixed-margin expectation is E(n11)=n1*n2/n; it does not model depth, sediment, habitat quality, survey effort or spatial correlation within strata. Positive association may be shared habitat or detection; negative association may reflect niche segregation or survey methods. No causal competition or facilitation.','Source and one-degree block summaries conditional on observed groups, repeated times and pairs dependent. Sources may overlap geography and provider. Do not use nominal row counts for independent inference. No global generalization. No raw records redistributed.']}
    (OUT/'results.json').write_text(json.dumps(o,indent=2,allow_nan=False)+'\n')
    summary={k:{'strata':s['strata'],'point_rows':s['point_rows'],'empty_and_mixed':s['empty_and_mixed'],'recurring_pairs':{p:{k:v for k,v in z.items() if k!='all_sources'} for p,z in s['pair_results'].items() if z['eligible_sources']>=2}} for k,s in o['panels'].items()}
    print('SPATIAL_JSON '+json.dumps(summary,allow_nan=False),flush=True)
