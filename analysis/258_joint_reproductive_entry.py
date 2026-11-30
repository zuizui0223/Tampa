#!/usr/bin/env python3
"""Joint reproductive entry and parent-shoot opportunity in Sawall et al. 2021.
One event per original parent per reproduction mode, not number of offspring or energy investment.
"""
import csv,io,hashlib,json,math,datetime as D,collections as C,sys,urllib.request as U
from pathlib import Path
import numpy as np
URL='https://doi.pangaea.de/10.1594/PANGAEA.937393?format=textfile'
RAW='c96c00fff4bb0a430d016d3a45317989b946de66ba7ebf11a255974175a24295'
O=Path('joint_reproduction');O.mkdir(exist_ok=True)
def get():
    with U.urlopen(U.Request(URL,headers={'User-Agent':'Tampa-research/1.0','Accept-Encoding':'identity'}),timeout=50) as f:b=f.read(1000001)
    assert len(b)<=1000000 and hashlib.sha256(b).hexdigest()==RAW
    (O/'937393.tsv').write_bytes(b)
    s=b.decode('utf-8-sig');r=list(csv.reader(io.StringIO(s.split('*/',1)[1].strip('\r\n')),delimiter='\t'))
    assert len(r)==577 and len(r[0])==12 and all(len(x)==12 for x in r)
    return r
def groups(a,k):
    d=C.defaultdict(list)
    for x in a:d[k(x)].append(x)
    return d
def mean(x):return float(np.mean(x))
def day(s):return D.date.fromisoformat(s).toordinal()
def main():
    r=get();d=[];miss=[];seen=set()
    for x in r[1:]:
        date,tank,box,arm=x[1:5];key=(tank,box,date);assert key not in seen;seen.add(key)
        assert arm in ('Ambient','Heat')
        if all(not y.strip() for y in x[5:]):miss.append(key);continue
        S,N,Nm,F,P,Np,Fp=map(float,x[5:])
        assert 0<=S<=6 and 0<=N<=6 and 0<=F<=S and S.is_integer() and N.is_integer() and F.is_integer()
        assert abs(F/6*100-Fp)<=.5 and abs(S/6*100-P)<=.5
        d.append(dict(date=date,tank=tank,box=int(box),arm=arm,S=S,C=N,F=F))
    assert len(d)==564 and len(miss)==12 and {x[:2] for x in miss}=={('E2','4')}
    a=[]
    for (arm,tank,date),v in sorted(groups(d,lambda x:(x['arm'],x['tank'],x['date'])).items()):
        a.append(dict(arm=arm,tank=tank,date=date,S=sum(x['S'] for x in v),C=sum(x['C'] for x in v),F=sum(x['F'] for x in v),initial=6*len(v)))
    dates=sorted({x['date'] for x in a});assert len(dates)==12
    windows={'all':dates,'early': [x for x in dates if x<='2016-04-29'],'late':[x for x in dates if x>'2016-04-29'],'after_first':dates[1:]}
    led=[]
    for tank,v in sorted(groups(a,lambda x:x['tank']).items()):
        v=sorted(v,key=lambda x:x['date']);assert len(v)==12 and len({x['initial'] for x in v})==1
        init=v[0]['initial'];assert sum(x['C'] for x in v)<=init and sum(x['F'] for x in v)<=init
        # Known interval only between observed visits. First event may span unknown exact exposure.
        # Area under recorded original-shoot count, trapezoid; not individual at-risk time (cannot track previous reproductive entry).
        for i,x in enumerate(v):
            x['exposure']=None if i==0 else (v[i-1]['S']+x['S'])/2*(day(x['date'])-day(v[i-1]['date']))
        for name,z in windows.items():
            q=[x for x in v if x['date'] in z];qe=[x for x in q if x['exposure'] is not None]
            Cn=sum(x['C'] for x in q);Fn=sum(x['F'] for x in q);ex=sum(x['exposure'] for x in qe)
            led.append(dict(tank=tank,arm=v[0]['arm'],window=name,initial=init,clonal=Cn,sexual=Fn,clonal_per_initial=Cn/init,sexual_per_initial=Fn/init,exposure=ex,exposure_clonal=sum(x['C'] for x in qe),exposure_sexual=sum(x['F'] for x in qe),end_original=q[-1]['S']/init))
    def summarize(v):
        Cn=sum(x['clonal'] for x in v);Fn=sum(x['sexual'] for x in v);ex=sum(x['exposure'] for x in v)
        return {'tanks':len(v),'initial':sum(x['initial'] for x in v),'C':Cn,'F':Fn,'mean_C_per_initial':mean([x['clonal_per_initial'] for x in v]),'mean_F_per_initial':mean([x['sexual_per_initial'] for x in v]),'sexual_event_share':Fn/(Cn+Fn) if Cn+Fn else None,'original_retained':mean([x['end_original'] for x in v]),'observed_parent_days':ex,'C_events_per1000_parent_days':1000*sum(x['exposure_clonal'] for x in v)/ex if ex else None,'F_events_per1000_parent_days':1000*sum(x['exposure_sexual'] for x in v)/ex if ex else None}
    rng=np.random.default_rng(20261201);out={}
    for name in windows:
        av=[x for x in led if x['arm']=='Ambient' and x['window']==name];hv=[x for x in led if x['arm']=='Heat' and x['window']==name];assert len(av)==len(hv)==6
        A,H=summarize(av),summarize(hv)
        ia=rng.integers(6,size=(40000,6));ih=rng.integers(6,size=(40000,6))
        def boot(v,ix):
            a={k:np.array([x[k] for x in v])[ix] for k in ('clonal','sexual','clonal_per_initial','sexual_per_initial','exposure','exposure_clonal','exposure_sexual')}
            c=a['clonal'].sum(1);f=a['sexual'].sum(1);e=a['exposure'].sum(1)
            return {'C':a['clonal_per_initial'].mean(1),'F':a['sexual_per_initial'].mean(1),'share':np.divide(f,f+c,out=np.full(len(f),np.nan),where=f+c>0),'C_rate':1000*a['exposure_clonal'].sum(1)/e,'F_rate':1000*a['exposure_sexual'].sum(1)/e}
        b1,b2=boot(av,ia),boot(hv,ih)
        ci={k:{'ci95':np.nanquantile(b2[k]-b1[k],[.025,.975]).tolist(),'valid':int(np.isfinite(b2[k]-b1[k]).sum())} for k in b1}
        # Relative response difference on initial-normalized cohort scale, not physiological allocation.
        # Ratio of F/C treatment responses only when both arm means positive.
        rr={k:H[k]/A[k] if A[k] else None for k in ('mean_C_per_initial','mean_F_per_initial','C_events_per1000_parent_days','F_events_per1000_parent_days')}
        out[name]={'ambient':A,'heat':H,'heat_over_ambient':rr,'delta_bootstrap':ci}
    assert out['all']['ambient']['F']==14 and out['all']['heat']['F']==10
    result={'source_doi':'10.1594/PANGAEA.937393','source_sha256':RAW,'source_header':r[0],'missing':miss,'dates':dates,'windows':out,'tank_ledger':led,'limits':['Original Sawall et al. methods count original shoots producing new shoots and seed-containing spathes once at first appearance. Neither event count is actual daughter shoots, number of seeds, nor biomass investment; modes may overlap within parent. Event share F/(F+C) not a fraction of plants or allocation.','First observation omitted from parent-day metric because interval start unknown; trapezoidal observed original-shoot days approximate exposure opportunity, not time until reproductive entry, death, or competing-risk process. Conditional on post-treatment survival; no causal mediation or per-survivor causal effect.','Known one missing heated box, unequal initial monitored shoots. Treatment comparison equal tank per initial; descriptive pooled event shares and observed parent-day rates; conditional tank bootstrap six tanks/arm. Earlier analysis already quantified shifted reproductive timing; new paired-mode comparison only, no independent replication.','Early cutoff from prior outcome-open study, no confirmatory p-values; no claim of terminal investment or seed output.']}
    (O/'result.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print('JOINT_JSON '+json.dumps({k:v for k,v in result.items() if k!='tank_ledger'},allow_nan=False))
if __name__=='__main__':main()
