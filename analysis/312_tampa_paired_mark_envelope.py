#!/usr/bin/env python3
"""Measurement-design sensitivity: same Tampa meter marks under paired vs pooled nulls."""
import collections as C,csv,datetime as D,importlib.util,io,json,math,re
from pathlib import Path
import numpy as np
sp=importlib.util.spec_from_file_location('envelope311',Path(__file__).with_name('311_stable_envelope_hidden_turnover.py'))
m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
tb=m.tb
O=Path('tampa_paired_mark_envelope');O.mkdir(exist_ok=True)
def geometry(r):
    try:
        x,y=float(r['decimalLongitude']),float(r['decimalLatitude'])
        b=float(re.search(r'bearing of\s+(-?\d+(?:\.\d+)?)\s+degrees',r['locationRemarks'],re.I).group(1))
        if not (math.isfinite(x) and math.isfinite(y) and -180<=x<=180 and -90<=y<=90 and -180<=b<=180):return None
        return (round(x,8),round(y,8),round(b,1))
    except (ValueError,TypeError,AttributeError):return None
def mark(r):
    s=r['locationID'].strip()
    try:
        x=float(s.rsplit(':',1)[-1])
        return (s,x) if math.isfinite(x) and s else None
    except (ValueError,TypeError):return None
def source():
    raw={k:tb.fetch(tb.FILES[k]) for k in ('event','occurrence','emof')}
    ca,ch,c2p=tb.parse_event(raw['event']);os,occ=tb.parse_occurrence(raw['occurrence'],c2p)
    cover,bad=tb.parse_cover(raw['emof'],os);assert len(ca)==1497
    geo={};marks={};audit=C.Counter()
    for r in csv.DictReader(io.StringIO(raw['event'].decode('utf-8'),newline='')):
        i=r['eventID'].strip()
        if i in ca:geo[i]=geometry(r)
        if i in c2p:marks[i]=mark(r)
    g=C.defaultdict(list)
    for pid,p in ca.items():
        ids=ch[pid];assert len(ids)==len(set(ids))
        mm=[marks.get(i) for i in ids]
        valid=all(x is not None for x in mm) and len(set(mm))==len(mm) and len({x[1] for x in mm if x is not None})==len(mm)
        audit['invalid_or_duplicate_mark_visits']+=int(not valid)
        audit['missing_geometry_visits']+=int(geo.get(pid) is None)
        rows={}
        if valid:
            for i,k in zip(ids,mm):
                x=[];bb=[];unknown=False
                for t in tb.SPECIES:
                    oo=occ[i].get(t,[]);x.append(int(bool(oo)))
                    if not oo:bb.append(0.);continue
                    vv=[v for o in oo for v in cover.get(o,[])]
                    if not vv or any(not 0<=v<=5 for v in vv):unknown=True;bb.append(np.nan)
                    else:bb.append(float(np.mean(vv)))
                v=np.nan if unknown else max(bb)
                rows[k]=x+[v,v]
        g[p['node_id'],p['year']].append(dict(region=p['water_body'],site=p['water_body'],station=p['node_id'],year=p['year'],
            day=D.date.fromisoformat(p['date']),taxa=tuple(tb.SPECIES.values()),marks=rows,geo=geo.get(pid),n=len(ids)))
    assert len(g)==1480
    by=C.defaultdict(list)
    for (s,y),z in g.items():
        if len(z)==1:by[s].append(z[0])
    ps=[];ret=[]
    for st,z in sorted(by.items()):
        z.sort(key=lambda a:a['year'])
        for a,b in zip(z,z[1:]):
            if b['year']!=a['year']+1 or a['region']!=b['region'] or min(a['n'],b['n'])<10 or m.season(a['day'],b['day'])>45:continue
            audit['original_311_eligible_pairs']+=1
            if not a['marks'] or not b['marks']:audit['invalid_mark_pairs']+=1;continue
            if a['geo'] is None or b['geo'] is None or a['geo']!=b['geo']:audit['geometry_mismatch_pairs']+=1;continue
            common=sorted(a['marks'].keys()&b['marks'].keys(),key=lambda x:(x[1],x[0]))
            if len(common)<10:audit['fewer_than_10_common_marks']+=1;continue
            ret.append(len(common)/min(a['n'],b['n']))
            aa={k:v for k,v in a.items() if k!='marks'}|{'mat':np.array([a['marks'][k] for k in common])}
            bb={k:v for k,v in b.items() if k!='marks'}|{'mat':np.array([b['marks'][k] for k in common])}
            ps.append((aa,bb));audit['common_marks']+=len(common)
            audit['pairs_ge20_common']+=int(len(common)>=20)
    audit['matched_pairs']=len(ps);audit['matched_nodes']=len({a['station'] for a,b in ps})
    return {'primary':ps,'same_month':[(a,b) for a,b in ps if a['day'].month==b['day'].month]},{
        'counts':dict(audit),'median_retained_fraction':float(np.median(ret)) if ret else None,
        'source_commit':tb.COMMIT,'source_blobs':{k:tb.FILES[k]['blob'] for k in raw}}
def drawer(mode):
    def draw(z,k,split,seed,key):
        S=len(z[0][0]['taxa']);rng=np.random.default_rng(m.keyseed(key,seed,k))
        first=k//2 if split else k;ca=[];cb=[];ea=[];eb=[]
        for a,b in sorted(z,key=lambda r:r[0]['station']):
            assert len(a['mat'])==len(b['mat']) and len(a['mat'])>=k
            # Sampling and permutation RNGs separate: every null has identical observed support.
            idx=rng.choice(len(a['mat']),k,replace=False);x=a['mat'][idx];y=b['mat'][idx]
            rr=np.random.default_rng(int(rng.integers(0,2**63-1)))
            if mode=='pooled':
                v=np.r_[x,y];pi=np.r_[np.arange(2*k)[None,:],np.argsort(rr.random((m.R,2*k)),axis=1)]
                xx=v[pi[:,:k]];yy=v[pi[:,k:]]
            else:
                n=k if mode=='paired' else 1
                sw=np.r_[np.zeros((1,n),bool),rr.random((m.R,n))<.5][:,:,None]
                xx=np.where(sw,y[None,:,:],x[None,:,:]);yy=np.where(sw,x[None,:,:],y[None,:,:])
                assert np.array_equal(xx[0],x,equal_nan=True) and np.array_equal(yy[0],y,equal_nan=True)
            u=lambda q:(q[:,:,:S].sum(2)>0).mean(1)
            ca.append(u(xx[:,:first,:]));cb.append(u(yy[:,:first,:]))
            ea.append(xx[:,first:,:] if split else xx);eb.append(yy[:,first:,:] if split else yy)
        return np.stack(ca,axis=1),np.stack(cb,axis=1),np.stack(ea,axis=1),np.stack(eb,axis=1)
    return draw
def main():
    m.selftest();ps,audit=source();out={}
    print('MARK_AUDIT '+json.dumps(audit,allow_nan=False),flush=True)
    for lab,k,split,seed in [('primary',10,True,31101),('primary',10,True,31102),('primary',20,True,31101),
                             ('primary',10,False,31101),('same_month',10,True,31101)]:
        g=m.groups(ps[lab],k);tag=str((lab,k,split,seed));out[tag]={}
        for mode in ('pooled','paired','transect'):
            m.group_draws=drawer(mode)
            rr=[m.calc(key,z,k,split,seed,False,.2) for key,z in g.items()]
            q=m.summarize(rr);out[tag][mode]=q
            print('MARK_PANEL '+tag+' '+mode+' '+json.dumps({x:y for x,y in q.items() if x!='by_region'},allow_nan=False),flush=True)
        z=out[tag]
        if 'metrics' in z['pooled']:
            for name in ('paired','transect'):
                assert z[name]['observed_composition_groups']==z['pooled']['observed_composition_groups']
                for f,v in z['pooled']['metrics'].items():
                    if 'observed' in v:assert abs(z[name]['metrics'][f]['observed']-v['observed'])<1e-12
    data={'audit':audit,'panels':out,'limits':['Same exact reported meter mark and stable parent geometry; not same shoots or exact physical point at centimetre resolution. Common-mark support differs from 311. All nulls use the same selected paired observations and sample split. Paired exchanges assume year labels exchangeable within each mark; whole transect swap preserves spatial dependence but neither is a causal mechanism test.','No new independent dataset or demographic inference. Local minus regional TV is compositional accounting, not causal compensation. BB endpoint is ordinal, not percent cover.']}
    (O/'results.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    print('MARK_JSON '+json.dumps(data|{'panels':{k:{n:{x:y for x,y in z.items() if x!='by_region'} for n,z in v.items()} for k,v in out.items()}},allow_nan=False),flush=True)
if __name__=='__main__':main()
