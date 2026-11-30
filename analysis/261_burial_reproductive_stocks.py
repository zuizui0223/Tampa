#!/usr/bin/env python3
"""Joint observed vegetative/flowering stocks under sediment burial.
Exact complete unit windows; never interpret planned destructive harvest as death."""
import csv,io,json,hashlib,zipfile,datetime as D,collections as C,sys
from pathlib import Path
import numpy as np
ARCH='599ff58a059764ecd50297b2b9f96a3890efd85f54e41db78368417c848efbd8'
RAW='e77629f1d7c6df9ad11ac442c28192a5ef3b400acb96c860bf4a879e2976955e'
ARMS=['control','5 cm burial','10 cm burial','20 cm burial']
def mean(v):return float(np.mean(v))
def groups(v,f):
    z=C.defaultdict(list)
    for x in v:z[f(x)].append(x)
    return z
def load(path):
    b=Path(path).read_bytes();assert hashlib.sha256(b).hexdigest()==ARCH
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        raw=z.read(next(k for k in z.namelist() if Path(k).name=='burial.tsv'))
    assert hashlib.sha256(raw).hexdigest()==RAW
    r=list(csv.reader(io.StringIO(raw.decode('utf-8-sig').split('*/',1)[1].strip('\r\n')),delimiter='\t'))
    assert len(r)==385 and r[0]==['Date/Time','Duration [days]','ID','Treat (sediment height)','Species','No (of shoots per unit)','No (of flowering shoots per unit)','Shoot den [#/m**2]','Shoot den [#/m**2] (of flowering shoots)']
    rows={};qc=C.Counter()
    for x in r[1:]:
        dt,days,id,arm,sp=x[:5];assert sp=='Zostera marina' and arm in ARMS and (id,dt) not in rows
        date=D.date.fromisoformat(dt)
        if all(y=='' for y in x[5:]):s=f=None
        else:
            s,f,sd,fd=map(float,x[5:]);assert s>=0 and f>=0 and s.is_integer() and f.is_integer() and sd==8*s and fd==8*f
            qc['flower_exceeds_recorded_shoot']+=int(f>s)
        rows[id,dt]={'id':id,'date':dt,'duration':int(days),'arm':arm,'S':s,'F':f}
    d=groups(list(rows.values()),lambda x:x['id']);assert len(d)==48 and all(len(v)==8 and len({x['arm'] for x in v})==1 for v in d.values())
    dates=sorted({x['date'] for x in rows.values()})
    audit={'rows':len(rows),'units':len(d),'recorded':sum(x['S'] is not None for x in rows.values()),'missing':sum(x['S'] is None for x in rows.values()),'unit_counts':dict(C.Counter(v[0]['arm'] for v in d.values())),'dates':dates,'duration_vs_calendar_days':[{'date':date,'duration':next(x['duration'] for x in rows.values() if x['date']==date),'calendar_days':(D.date.fromisoformat(date)-D.date.fromisoformat(dates[0])).days} for date in dates],'qc':dict(qc)}
    return d,dates,audit
def integration(x,t):
    return float(np.sum((x[:-1]+x[1:])/2*np.diff(t))/(t[-1]-t[0]))
def run(d,dates,idx,seed):
    # Retain same exact units over each complete window, no missing values imputed.
    dates=dates[:idx+1];t=np.array([D.date.fromisoformat(x).toordinal() for x in dates])
    v=[]
    for id,rows in d.items():
        z={x['date']:x for x in rows}
        if any(z[x]['S'] is None for x in dates):continue
        S=np.array([z[x]['S'] for x in dates]);F=np.array([z[x]['F'] for x in dates]);init=S[0]
        if init<=0:continue
        # Paper analyzes vegetative shoot density and fertile shoot density separately.
        # Keep raw recorded S; alternative S-F if S were total, only when feasible.
        alt=S-F
        v.append({'id':id,'arm':rows[0]['arm'],'initial':float(init),'initial_flower':float(F[0]),'S':S.tolist(),'F':F.tolist(),'last_S':float(S[-1]),'last_F':float(F[-1]),'net_S':float(S[-1]/init),'mean_S':integration(S,t),'mean_F':integration(F,t),'mean_S_per_initial':integration(S,t)/init,'mean_F_per_initial':integration(F,t)/init,'alt_mean_V_per_initial':integration(alt,t)/alt[0] if (alt>=0).all() and alt[0]>0 else None})
    a=groups(v,lambda x:x['arm']);rng=np.random.default_rng(seed)
    fields=['last_S','last_F','net_S','mean_S','mean_F','mean_S_per_initial','mean_F_per_initial','alt_mean_V_per_initial']
    def summ(v):
        return {'n':len(v),'mean_S_by_date':np.mean([x['S'] for x in v],axis=0).tolist(),'mean_F_by_date':np.mean([x['F'] for x in v],axis=0).tolist(),**{f:mean([x[f] for x in v if x[f] is not None]) if any(x[f] is not None for x in v) else None for f in fields}}
    arm={k:summ(z) for k,z in a.items()};c=a.get('control',[]);out={}
    for k,z in a.items():
        if k=='control' or min(len(c),len(z))<3:continue
        ca,za=arm['control'],arm[k];res={}
        for f in fields:
            x=np.array([r[f] for r in c if r[f] is not None]);y=np.array([r[f] for r in z if r[f] is not None])
            if min(len(x),len(y))<3:continue
            xi=rng.integers(len(x),size=(20000,len(x)));yi=rng.integers(len(y),size=(20000,len(y)))
            dif=y[yi].mean(1)-x[xi].mean(1)
            res[f]={'delta':float(y.mean()-x.mean()),'ratio':float(y.mean()/x.mean()) if x.mean()>0 else None,'conditional_ci95_delta':np.quantile(dif,[.025,.975]).tolist()}
        # Difference in control-normalized, baseline-adjusted season means for two modes,
        # descriptive relative response, not physical allocation.
        x=np.array([[r['mean_S_per_initial'],r['mean_F_per_initial']] for r in c]);y=np.array([[r['mean_S_per_initial'],r['mean_F_per_initial']] for r in z])
        xb=x[rng.integers(len(x),size=(20000,len(x)))].mean(1);yb=y[rng.integers(len(y),size=(20000,len(y)))].mean(1)
        good=(xb>0).all(1)
        diff=yb[good,1]/xb[good,1]-yb[good,0]/xb[good,0]
        res['relative_F_minus_S']={'point':float(y.mean(0)[1]/x.mean(0)[1]-y.mean(0)[0]/x.mean(0)[0]) if (x.mean(0)>0).all() else None,'ci95_conditional':np.quantile(diff,[.025,.975]).tolist() if len(diff) else None,'valid_draws':int(good.sum())}
        out[k]=res
    return {'dates':dates,'arm':arm,'contrasts':out,'units':v}
def main():
    d,dates,audit=load(sys.argv[1]);panels={str(i):run(d,dates,i,20261201+i) for i in (2,4,7)}
    available={}
    for dt in dates:
        available[dt]={k:{'n':len(a),'mean_S':mean([r['S'] for r in a]) if a else None,'mean_F':mean([r['F'] for r in a]) if a else None} for k in ARMS for a in [[r for v in d.values() for r in v if r['arm']==k and r['date']==dt and r['S'] is not None]]}
    out={'source_archive':ARCH,'source_sha256':RAW,'audit':audit,'available_by_date':available,'panels':panels,'limits':['Original paper reports vegetative and fertile density separately. Raw S label is number of shoots, not explicit vegetative; retain source S, sensitivity S-F where possible. Standing shoots, not verified clonal births, seed output or allocation.','Original randomized interspersed 50 units; deposited 48. Destructive harvest at 4/8/16wk, blank later rows not dead, 20cm treatment removed after 10wk then recovery, not continuing same exposure. Fixed complete-window units, one field site, unknown assigned duration labels. No independent replication across sites.','Use actual dates for trapezoidal time-average, not inconsistent Duration field. Primary through July16 (nominal day70); May7-Jun12 and full observation window separate different cohort support. No arbitrary peak selection. Plot bootstrap conditional on complete units, not a design-exact test or correction for selective sampling.','Source already reports reduced flowering despite shoot proliferation under 5cm burial. Novel calculation is joint common-unit/time stock ratios and baseline adjustment, not a discovery of the burial mechanism. No fauna manipulated, no evidence of terminal investment or resource transfer.']}
    Path(sys.argv[2]).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('BURIAL_RESULT '+json.dumps({**out,'panels':{k:{j:x for j,x in v.items() if j!='units'} for k,v in panels.items()}},allow_nan=False))
if __name__=='__main__':main()
