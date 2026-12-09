#!/usr/bin/env python3
"""316: independent spatial/date joins, not an event crosswalk. Public CC BY 4.0 data."""
import collections as C,csv,datetime as D,hashlib,importlib.util,io,json,math,urllib.request as U
from pathlib import Path
import numpy as np
sp=importlib.util.spec_from_file_location('indo314',Path(__file__).with_name('314_indopacific_fish_habitat.py'))
m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('indopacific_colocated');O.mkdir(exist_ok=True)
I=Path('indopacific_public_inputs');I.mkdir(exist_ok=True)
PINS={'plant':'c6c8e1a8f7e94883789bf8df75cd19496e25d2ae889262b29aaa5c8b477cf40b','fish':'555735c41e1f997754f691ce515c25b193b1c3d881af7e7ac36bd23a7be9fe8d'}
def fetch(kind):
    doi=m.DOIS[kind];errors=[]
    for url in ('https://doi.org/'+doi,'https://doi.pangaea.de/'+doi+'?format=textfile'):
        try:
            req=U.Request(url,headers={'Accept':'text/tab-separated-values','Accept-Encoding':'identity','User-Agent':'Seagrass research data audit/1.0'})
            with U.urlopen(req,timeout=90) as f:b=f.read(20_000_001)
            assert len(b)<=20_000_000
            sha=hashlib.sha256(b).hexdigest()
            assert sha==PINS[kind],('source hash drift',sha,PINS[kind])
            lines=b.decode('utf-8-sig').splitlines();ix=[i for i,s in enumerate(lines) if s.startswith('Event\t')]
            assert len(ix)==1
            rr=list(csv.reader(io.StringIO('\n'.join(lines[ix[0]:])),delimiter='\t'))
            h=rr[0];a=[r for r in rr[1:] if any(x.strip() for x in r)]
            assert all(len(r)==len(h) for r in a)
            assert (len(h),len(a))==((28,880) if kind=='plant' else (379,300))
            (I/(kind+'.tsv')).write_bytes(b)
            return h,a,{'doi':doi,'sha256':sha,'url':url,'rows':len(a),'columns':len(h),'bytes':len(b)}
        except Exception as e:errors.append({'url':url,'error':repr(e)})
    raise RuntimeError(errors)
def iso(s):
    try:return D.date.fromisoformat(s.strip()[:10])
    except (ValueError,TypeError):return None
def xy(r):
    x,y=m.num(r[1]),m.num(r[2])
    if x is None or y is None or not -90<=x<=90 or not -180<=y<=180:return None
    return x,y
def loc(r,plant):
    ix=(7,8,9,4) if plant else (6,8,9,12)
    z=tuple(m.normalized(r[i]) for i in ix)
    return z if all(z) else None
def dist(a,b):
    la,lo,lb,lp=map(math.radians,(*a,*b))
    z=math.sin((lb-la)/2)**2+math.cos(la)*math.cos(lb)*math.sin((lp-lo)/2)**2
    return 2*6371008.8*math.asin(math.sqrt(min(1,max(0,z))))
def meta(p,f):
    P=C.defaultdict(list);F={};a=C.Counter()
    for r in p:P[r[0]].append(r)
    for r in f:
        assert r[0] not in F
        F[r[0]]=r
    pp=[];ff=[]
    for e,rows in sorted(P.items()):
        if len(rows)!=5 or sorted(m.num(r[6]) or -1 for r in rows)!=[1,2,3,4,5] or len({r[5] for r in rows})!=5:
            a['invalid_five_quadrat_event']+=1;continue
        k={loc(r,True) for r in rows};d={iso(r[3]) for r in rows};z=[xy(r) for r in rows]
        if len(k)!=1 or None in k or len(d)!=1 or None in d or any(x is None for x in z):
            a['invalid_plant_meta']+=1;continue
        pp.append(dict(event=e,loc=next(iter(k)),day=next(iter(d)),coords=z,raw=rows))
    for e,r in sorted(F.items()):
        k=loc(r,False);d=iso(r[5]);z=xy(r)
        if k is None or d is None or z is None:a['invalid_fish_meta']+=1;continue
        ff.append(dict(event=e,loc=k,day=d,coords=z,raw=r))
    a.update(plant_events=len(P),fish_events=len(F),valid_plant_events=len(pp),valid_fish_events=len(ff))
    return pp,ff,dict(a)
def qtl(x):
    return [float(v) for v in np.quantile(x,[0,.25,.5,.75,1])] if len(x) else []
def candidates(pp,ff):
    idx=C.defaultdict(list)
    for p in pp:idx[p['loc']].append(p)
    out={}
    for f in ff:
        out[f['event']]=[(p,abs((p['day']-f['day']).days),max(dist(a,f['coords']) for a in p['coords']))
            for p in idx[f['loc']]]
    return out
def plant_values(p):
    rr=p['raw'];c=[m.num(r[10]) for r in rr]
    if any(x is None or not 0<=x<=100 for x in c):return None,'invalid_total_cover'
    positive=np.array(c)>0
    if not positive.any():return None,'no_positive_quadrat'
    h=[m.num(r[25]) for r in rr]
    if any(h[i] is None or h[i]<0 for i in range(5) if positive[i]):return None,'invalid_positive_height'
    def avg(col):
        a=[m.num(r[col]) for r in rr]
        return float(np.mean(a)) if all(v is not None and 0<=v<=100 for v in a) else None
    return dict(occupancy=float(positive.mean()),cover=float(np.mean(c)),
        height=float(np.mean([v for i,v in enumerate(h) if positive[i]])),algae=avg(11),epiphytes=avg(12)),None
def fish_values(f):
    r=f['raw'];de,vi=m.num(r[17]),m.num(r[18]);cs=[m.num(x) for x in r[23:]]
    if de is None or vi is None or min(de,vi)<0:return None,'invalid_depth_visibility'
    if any(x is None or x<0 or x!=int(x) for x in cs):return None,'incomplete_fish_vector'
    return dict(depth=de,visibility=vi,maxn_sum=float(sum(cs)),richness=int(sum(x>0 for x in cs)),
        fishing=m.normalized(r[14]),protection=m.normalized(r[15])),None
def matched(pp,ff,cc,meters,days):
    ledger=C.defaultdict(list);a=C.Counter();delta=[];distance=[];labels=0
    by={p['event']:p for p in pp}
    for f in ff:
        eligible=[(p,d,x) for p,d,x in cc[f['event']] if d<=days and x<=meters+1e-9]
        a['candidate_fish']+=bool(eligible)
        a['ambiguous_fish']+=len(eligible)>1
        if len(eligible)!=1:continue
        p,d,x=eligible[0];ledger[p['event']].append(f)
        delta.append(d);distance.append(x);labels+=p['event']==f['event']
    a.update(unique_matched_fish=sum(map(len,ledger.values())),matched_plant_events=len(ledger),matching_event_label=labels)
    audit={'counts':dict(a),'date_difference_days_quantiles':qtl(delta),'max_quadrat_distance_m_quantiles':qtl(distance),
        'matched_fish_per_plant':dict(C.Counter(map(len,ledger.values()))),
        'matched_plant_countries':dict(C.Counter(by[e]['loc'][0] for e in ledger))}
    rows=[]
    for e,fs in sorted(ledger.items()):
        p=by[e];pl,err=plant_values(p)
        if err:a[err]+=1;continue
        vals=[]
        for f in fs:
            v,err=fish_values(f)
            if err:a[err]+=1;continue
            vals.append(v)
        if not vals:a['plant_no_valid_fish']+=1;continue
        country,area,site,season=p['loc'];z=tuple(np.mean(np.array(p['coords']),axis=0))
        # Equal vegetation event weight, repeated fish records summarized before any modeling.
        r=dict(event=e,code=e,date=p['day'].isoformat(),country=country,area=area,site=site,season=season,xy=z,fish_replicates=len(vals),**pl)
        for k in ('depth','visibility','maxn_sum','richness'):r[k]=float(np.mean([v[k] for v in vals]))
        for k in ('fishing','protection'):
            v={q[k] for q in vals};r[k]=next(iter(v)) if len(v)==1 else 'mixed'
        rows.append(r)
    a['retained_plant_events']=len(rows);a['retained_fish_events']=sum(r['fish_replicates'] for r in rows)
    audit['counts']=dict(a)
    return rows,audit
def panel(rows):
    return {'support':m.support(rows),'fish_replicates':sum(r['fish_replicates'] for r in rows),
        'within':m.regression(rows),'context_sensitivity':m.regression(rows,True),
        'leave_country_out':{c:m.regression([r for r in rows if r['country']!=c]) for c in sorted({r['country'] for r in rows})},
        'held_site':m.predictions(rows,m.site),'held_country':m.predictions(rows,lambda r:r['country'])}
def main():
    out={'status':'source_pending','sources':{},'panels':{}}
    def save():
        (O/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    try:
        ph,p,pm=fetch('plant');out['sources']['plant']=pm;save()
        fh,f,fm=fetch('fish');out['sources']['fish']=fm;save()
    except Exception as e:
        out.update(status='STOP_source',error=repr(e));save()
        print('COLOCATED_JSON '+json.dumps(out,allow_nan=False),flush=True);return
    pp,ff,a=meta(p,f);cc=candidates(pp,ff);out['metadata_audit']=a
    out['label_diagnostic']={'shared_labels':len({p['event'] for p in pp}&{f['event'] for f in ff}),
        'shared_labels_same_day_2m_same_site_season':sum(p['event']==f['event'] and d==0 and x<=2 for f in ff for p,d,x in cc[f['event']])}
    for lab,meters,days in [('primary',2,7),('same_day',2,0),('longer_window',2,14),('wider_radius',10,7)]:
        rows,au=matched(pp,ff,cc,meters,days)
        print('COLOCATED_SUPPORT '+lab+' '+json.dumps(au,allow_nan=False),flush=True)
        full=[r for r in rows if r['occupancy']==1]
        out['panels'][lab]={'radius_m':meters,'days':days,'match_audit':au,'full_occupancy':panel(full),'any_positive':panel(rows)}
        if lab=='primary':out['panels'][lab]['one_fish_per_plant']=panel([r for r in full if r['fish_replicates']==1])
        save()
    out['status']='EXECUTED';out['limits']=['Spatially colocated short-window surveys, not a verified paired original event. No event-label or nearest-neighbor matching; ambiguous vegetation events rejected. Reported coordinates may be imperfect; different survey dates and deployment effort may matter.','Fish summed MaxN is a relative observation index, recorded-category count is not true species richness. Fish replicate means aggregated to vegetation event before modeling.','Cross-sectional descriptive association, not cause or temporal recovery. Country and local site transfer tests hold whole groups out but spatial sampling is nonrandom.']
    save();print('COLOCATED_JSON '+json.dumps(out,allow_nan=False),flush=True)
if __name__=='__main__':main()
