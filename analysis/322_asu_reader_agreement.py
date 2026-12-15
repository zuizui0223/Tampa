"""322. Reader agreement on shared nominal frame sets, not habitat effects.
Run after 321 from repository root. Source Yarnall et al. BCO-DMO 891779.1.
"""
from collections import defaultdict, Counter
from pathlib import Path
from statistics import mean, median
import json

def audit(a):
    groups=defaultdict(dict)
    raw={tuple(k):z for k,z in a}
    near={k[4] for k,z in a if k[3]=='NP'}
    assert len(near)==1
    ref=next(iter(near))
    support=Counter()
    for (s,d,m,h,b),z in a:
        assert b is not None and d and h
        frames=defaultdict(list)
        for f,j,v,t in z:
            assert j is not None and v is not None and v>=0
            frames[j].append(v)
        if h=='NP' or (h=='LP' and b==ref):
            support[m+' '+h+' reference']+=1
        groups[s,d,m,h][b]=frames
    for (s,d,m,h),v in groups.items():
        if h!='LP' or (s,d,m,'NP') not in groups:continue
        for same in [True,False]:
            for k in (0,3,5):
                label=f'{m} {"same" if same else "any"} k{k}'
                def ok(w):
                    return any((not same or b==ref) and sum(max(x)>0 for x in f.values())>=k for b,f in w.items())
                support[label]+=int(ok(v) and ok(groups[s,d,m,'NP']))
    pairs=[]
    for (s,d,m,h),v in groups.items():
        if ref not in v:continue
        for b in sorted(set(v)-near):
            x,y=v[ref],v[b]
            if len(x)!=10 or x.keys()!=y.keys():
                support['nonmatching sets']+=1
                continue
            times=[[t for (S,D,M,H,B),z in a if (S,D,M,H,B)==(s,d,m,h,i) for f,j,l,t in z] for i in (ref,b)]
            if any(None in ts or max(ts)-min(ts)>120 for ts in times):
                support['time span excluded']+=1
                continue
            if any(0 in u and max(u)>0 for u in [*x.values(),*y.values()]):
                support['mixed excluded']+=1
                continue
            cells=Counter()
            delta=[]
            for j in sorted(x):
                i=int(max(x[j])>0)
                k=int(max(y[j])>0)
                cells[str(i)+str(k)]+=1
                if i and k:delta.append(mean(x[j])-mean(y[j]))
            # Require identical actual frame, a single positive row per reader,
            # and the original offset limit. Fish identity remains unknown.
            exact=[]
            for j in sorted(x):
                left,right=([r for r in raw[s,d,m,h,i] if r[1]==j] for i in (ref,b))
                if len(left)==len(right)==1:
                    f,_,l,_=left[0]
                    g,_,r,_=right[0]
                    if f==g and abs(f-j)<=5 and min(l,r)>0:exact.append(l-r)
            pairs.append(dict(site=s,date=d,month=m,habitat=h,other=b,exact=exact,cells=dict(cells),
                              shared_size_difference=mean(delta) if delta else None))
    def summary(rows):
        c=Counter()
        for r in rows:c.update(r['cells'])
        n=sum(c.values())
        u=2*c['11']+c['10']+c['01']
        z=[r['shared_size_difference'] for r in rows if r['cells'].get('11',0)>=3]
        exact=[d for r in rows for d in r['exact']]
        return dict(larger=sum(d>0 for d in z),exact_frames=len(exact),
                    exact_positive=sum(d>0 for d in exact),exact_median=median(exact) if exact else None,pairs=len(rows),sites=len(set(r['site'] for r in rows)),cells=dict(c),
                    agreement=(c['11']+c['00'])/n if n else None,
                    positive_agreement=2*c['11']/u if u else None,
                    eligible_size_pairs=len(z),median_diff_cm=median(z) if z else None,
                    median_abs_diff_cm=median(map(abs,z)) if z else None)
    return dict(reference=ref,upper_bounds=dict(support),summary={str((h,b)):summary([r for r in pairs if r['habitat']==h and r['other']==b]) for h,b in sorted(set((r['habitat'],r['other']) for r in pairs))},pairs=pairs)

if __name__=='__main__':
    source=json.loads(Path('asu_support/results.json').read_text())
    assert source['report']['meta']['sha256']=='d406eac0a2782e48eaf3907a9bbe6aeb92b89e89e2b6e82fec0508d8b3695e64'
    result=audit(source['groups'])
    Path('asu_support/reader.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='pairs'}))
