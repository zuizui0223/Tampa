#!/usr/bin/env python3
"""Depth/history matched annual spatial continuity; pinned Japan/TBEP surveys."""
import collections as C,csv,datetime as D,importlib.util,io,itertools,json,math
from pathlib import Path
import networkx as nx
import numpy as np
sp=importlib.util.spec_from_file_location('m309',Path(__file__).with_name('309_spatial_filling_temporal_continuity.py'))
m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('historical_habitat_template');O.mkdir(exist_ok=True)
def season(a,b):
    x,y=[D.date(2000,t.month,t.day).timetuple().tm_yday for t in (a,b)]
    d=abs(x-y);return min(d,366-d)
def daydiff(a,b):
    return season(a,b)
def depth(row):
    try:
        lo=float(row['minimumDepthInMeters']);hi=float(row['maximumDepthInMeters'])
        if not (math.isfinite(lo) and math.isfinite(hi) and 0<=lo<=hi):return None
        return (lo+hi)/2
    except (ValueError,TypeError,KeyError):return None
def jp_data():
    j=m.m.m.jp;a,q,names=j.m.load();v=j.m.visits(a,q);assert len(v)==640
    by=C.defaultdict(list)
    for x in v:by[(x['site'],x['station'],x['year'])].append(x)
    hist=C.defaultdict(list)
    def conv(x):
        return dict(region=j.reg(x['site']),site=x['site'],station=str((x['site'],x['station'])),year=x['year'],
            day=x['day'],taxa=tuple(names[t] for t in x['panel']),n=20,c=x['x'].sum(0),dep=x['dep'] if x['dep']>=0 else None,
            lat=x['lat'],lon=x['lon'])
    for z in by.values():
        if len(z)==1:
            p=conv(z[0]);hist[p['station']].append(p)
    out={}
    for exact in (False,True):
        pairs,_=j.pairs(v,exact);assert len(pairs)==(369 if exact else 476)
        out['exact' if exact else 'primary']=[(conv(a),conv(b)) for a,b in pairs]
    visits=[x for z in hist.values() for x in z]
    return out,hist,{'visits':len(v),'unique_station_years':len(visits),'depth_available':sum(x['dep'] is not None for x in visits),'source_hash':j.m.HASH}
def tb_data():
    tb=m.m.m.tb;raw={k:tb.fetch(tb.FILES[k]) for k in ('event','occurrence')}
    ca,ch,c2p=tb.parse_event(raw['event']);_,occ=tb.parse_occurrence(raw['occurrence'],c2p)
    assert len(ca)==1497
    depths={};parent_dep={};points_dep=C.defaultdict(list)
    for r in csv.DictReader(io.StringIO(raw['event'].decode('utf-8'),newline='')):
        eid=r['eventID'].strip();d=depth(r)
        if eid in ca and d is not None:parent_dep[eid]=d
        if eid in c2p and d is not None:points_dep[c2p[eid]].append(d)
    for pid in ca:
        if pid in parent_dep:depths[pid]=(parent_dep[pid],'parent')
        elif len(points_dep[pid])>=.8*len(ch[pid]):depths[pid]=(float(np.median(points_dep[pid])),'point_median')
        else:depths[pid]=(None,'missing')
    g=C.defaultdict(list)
    for pid,p in ca.items():
        ids=ch[pid];assert len(ids)==len(set(ids))
        dd,ds=depths[pid]
        x=dict(region=p['water_body'],site=p['water_body'],station=p['node_id'],year=p['year'],day=D.date.fromisoformat(p['date']),
            taxa=tuple(tb.SPECIES.values()),n=len(ids),c=np.array([sum(bool(occ[i].get(t,[])) for i in ids) for t in tb.SPECIES]),
            dep=dd,depth_source=ds)
        g[x['station'],x['year']].append(x)
    assert len(g)==1480
    hist=C.defaultdict(list)
    for z in g.values():
        if len(z)==1:hist[z[0]['station']].append(z[0])
    pairs=[]
    for st,z in sorted(hist.items()):
        z.sort(key=lambda r:r['year'])
        for a,b in zip(z,z[1:]):
            if b['year']==a['year']+1 and b['region']==a['region'] and min(a['n'],b['n'])>=10 and season(a['day'],b['day'])<=45:pairs.append((a,b))
    return {'primary':pairs,'same_month':[(a,b) for a,b in pairs if a['day'].month==b['day'].month]},hist,{
        'visits':len(ca),'unique_station_years':sum(map(len,hist.values())),'depth_sources':dict(C.Counter(s for d,s in depths.values())),
        'source_commit':tb.COMMIT,'source_blobs':{n:tb.FILES[n]['blob'] for n in raw}}
def q(x,j,k):
    return float(m.qprob(x['n'],np.array(x['c'][j],dtype=int),k))
def old_ok(a,x,jp,k):
    if a['site']!=x['site'] or a['taxa']!=x['taxa'] or x['n']<max(k,10 if not jp else k) or season(a['day'],x['day'])>45:return False
    if jp:
        if a['dep'] is None or x['dep'] is None or abs(a['dep']-x['dep'])>1:return False
        return m.m.m.jp.m.dist(a,x)<=100
    return True
def make_rows(pairs,hist,jp,k,hmin,minstations):
    groups=C.defaultdict(list);audit=C.Counter()
    for a,b in pairs:
        if min(a['n'],b['n'])<k:continue
        h=[x for x in hist[a['station']] if 1<=a['year']-x['year']<=5 and old_ok(a,x,jp,k)]
        v=[x for x in hist[a['station']] if 6<=a['year']-x['year']<=10 and old_ok(a,x,jp,k)]
        if len(h)<hmin:audit['insufficient_history_pairs']+=1;continue
        audit['history_eligible_pairs']+=1
        groups[a['region'],a['site'],a['year'],a['taxa']].append((a,b,h,v))
    out={}
    for key,z in sorted(groups.items()):
        if len(z)<minstations:continue
        assert len({a['station'] for a,b,h,v in z})==len(z)
        z=sorted(z,key=lambda x:x[0]['station'])
        n=np.array([a['n'] for a,b,h,v in z])[:,None];c=np.array([a['c'] for a,b,h,v in z])
        pre=(c/n).mean(0);use=(pre>=.05-1e-12)&(pre<=.95+1e-12)&(c.sum(0)>=5)&((n-c).sum(0)>=5)
        for j,t in enumerate(key[3]):
            if not use[j]:continue
            rows=[]
            for a,b,h,v in z:
                rows.append(dict(station=a['station'],day0=a['day'],day1=b['day'],depth0=a['dep'],depth1=b['dep'],
                  history=float(np.mean([q(x,j,k) for x in h])),history_n=len(h),
                  historical_freq=float(np.mean([x['c'][j]/x['n'] for x in h])),
                  early=float(np.mean([q(x,j,k) for x in v])) if v else None,
                  q0=q(a,j,k),q1=q(b,j,k)))
            out[key+(t,)]=rows
        if use.any():audit['groups']+=1;audit['station_pairs']+=len(z)
    return out,dict(audit)
def match(rows,history_tol,depth_tol,samemonth=False):
    G=nx.Graph();G.add_nodes_from(range(len(rows)))
    for i,j in itertools.combinations(range(len(rows)),2):
        a,b=rows[i],rows[j]
        if abs(a['history_n']-b['history_n'])>1:continue
        dates=[season(a[f],b[f]) for f in ('day0','day1')]
        if max(dates)>45:continue
        if samemonth and any(a[f].month!=b[f].month for f in ('day0','day1')):continue
        hd=abs(a['history']-b['history'])
        if history_tol is not None and hd>history_tol+1e-12:continue
        dd=0.
        if depth_tol is not None:
            if any(a[f] is None or b[f] is None for f in ('depth0','depth1')):continue
            depths=[abs(a[f]-b[f]) for f in ('depth0','depth1')]
            if max(depths)>depth_tol+1e-12:continue
            dd=sum(depths)/(2*depth_tol)
        # In the unrestricted reference, do not minimize history differences.
        cost=(hd/(history_tol or 1) if history_tol is not None else 0)+dd+sum(dates)/90+.001*abs(a['history_n']-b['history_n'])
        G.add_edge(i,j,weight=-cost-1e-9*(i*len(rows)+j))
    return sorted(tuple(sorted(x)) for x in nx.max_weight_matching(G,maxcardinality=True))
def paircalc(rows,edges):
    if len(edges)<2:return None
    a=[rows[i] for i,j in edges];b=[rows[j] for i,j in edges]
    dif=lambda f:np.array([x[f]-y[f] for x,y in zip(a,b)])
    x=dif('q0');y=dif('q1');h=dif('history')
    xx=np.array([z['q0'] for z in a+b]);yy=np.array([z['q1'] for z in a+b])
    if xx.mean()<=1e-12:return None
    cov=float(np.mean(x*y)/4);full=float(np.mean(xx*yy)-xx.mean()*yy.mean())
    r={'pairs':len(edges),'cov':cov,'cond':cov/xx.mean(),'unrestricted_same_sites':full/xx.mean(),
       'abs_history_difference':float(np.abs(h).mean()),'abs_source_difference':float(np.abs(x).mean()),
       'abs_target_difference':float(np.abs(y).mean()),'history_n':float(np.mean([z['history_n'] for z in a+b])),
       'mean_q0':float(xx.mean()),'mean_q1':float(yy.mean()),'early_pairs':0}
    for field in ('depth0','depth1'):
        ds=[abs(x[field]-y[field]) for x,y in zip(a,b) if x[field] is not None and y[field] is not None]
        r['abs_'+field+'_difference']=float(np.mean(ds)) if ds else None
    ii=[i for i,(u,v) in enumerate(zip(a,b)) if u['early'] is not None and v['early'] is not None]
    r['early_pairs']=len(ii)
    if ii:
        q0=np.mean([z['q0'] for i in ii for z in (a[i],b[i])])
        if q0>1e-12:
            e=np.array([a[i]['early']-b[i]['early'] for i in ii])
            r['early_control']=float(np.mean(x[ii]*e)/4/q0)
            r['future_on_early_support']=float(np.mean(x[ii]*y[ii])/4/q0)
            r['future_minus_early']=r['future_on_early_support']-r['early_control']
    return r
def agg(rr,field):
    z=C.defaultdict(lambda:C.defaultdict(lambda:C.defaultdict(list)))
    for r in rr:
        if r.get(field) is not None:z[r['region']][r['year']][r['group']].append(r[field])
    v={k:float(np.mean([np.mean([np.mean(x) for x in groups.values()]) for groups in years.values()])) for k,years in z.items()}
    return {'mean':float(np.mean(list(v.values()))) if v else None,'regions':len(v),'by_region':v,
        'positive_regions':sum(x>0 for x in v.values()),'rows':sum(r.get(field) is not None for r in rr),
        'leave_region_out':{k:float(np.mean([x for j,x in v.items() if j!=k])) for k in v if len(v)>1}}
def summarize(rr,audit):
    fs=['cov','cond','unrestricted_same_sites','abs_history_difference','abs_source_difference','abs_target_difference',
        'abs_depth0_difference','abs_depth1_difference','history_n','mean_q0','mean_q1','early_control','future_on_early_support','future_minus_early']
    return {'audit':audit,'matched_taxon_groups':len(rr),'matched_pairs':sum(r['pairs'] for r in rr),
      'earlier_control_pairs':sum(r['early_pairs'] for r in rr),'species':len({r['taxon'] for r in rr}),
      'regions':len({r['region'] for r in rr}),'adequate_support':len(rr)>=20 and len({r['region'] for r in rr})>=3,
      'metrics':{f:agg(rr,f) for f in fs},
      'taxon':{s:agg([r for r in rr if r['taxon']==s],'cond') for s in sorted({r['taxon'] for r in rr})}}
def execute(groups,ht,dt,sm):
    rr=[];audit=C.Counter()
    for key,rows in groups.items():
        audit['eligible_taxon_groups']+=1
        edges=match(rows,ht,dt,sm)
        z=paircalc(rows,edges)
        if z is None:audit['insufficient_pair_or_source_support']+=1;continue
        rr.append(z|{'region':key[0],'year':key[2],'group':key[:-1],'taxon':key[-1]})
    return summarize(rr,dict(audit))
def selftest():
    a=[dict(history=.2,history_n=3,day0=D.date(2000,6,1),day1=D.date(2001,6,1),depth0=1.,depth1=1.,q0=i/3,q1=i/3,early=i/3) for i in range(4)]
    e=match(a,.1,.5);assert len(e)==2
    z=paircalc(a,[(0,1),(2,3)]);assert abs(z['cov']-1/36)<1e-12 and abs(z['future_minus_early'])<1e-12
def main():
    selftest();j,jh,ja=jp_data();t,th,ta=tb_data()
    data={'source_audit':{'Japan':ja,'Tampa':ta},'panels':{},'limits':['History only uses earlier unique visits. Matching on observed q and depth cannot establish biological memory, because earlier measurements are noisy and unmeasured stable habitat/detectability may remain. Target depth/timing is used for explanatory matching, not prospective forecasting.','Disjoint sites within taxon-group, reused across taxa and years. At least two matched dyads per taxon-group and positive source detection probability; report changing support. No independent population p-values or causal decomposition. Earlier control support is conditional on additional historic records.']}
    for name,panel,hist in [('Japan',j,jh),('Tampa',t,th)]:
        out={}
        for label,pairs in panel.items():
            cache={}
            for k,hn,mn,ht,dt,sm in [(5,3,6,.10,None,False),(5,3,6,.10,.5,False),(5,3,6,None,None,False),(5,3,6,None,.5,False),
                (5,3,6,.05,None,False),(5,3,6,.20,None,False),(5,4,6,.10,None,False),(10,3,6,.10,None,False),
                (5,3,4,.10,None,False),(5,3,6,.10,1.,False),(5,3,6,.10,None,True)]:
                if label!='primary' and (k,hn,mn,ht,dt,sm) not in ((5,3,6,.10,None,False),(5,3,6,.10,.5,False)):continue
                ck=(k,hn,mn)
                if ck not in cache:cache[ck]=make_rows(pairs,hist,name=='Japan',k,hn,mn)
                groups,au=cache[ck]
                v=execute(groups,ht,dt,sm)|{'available_pairs':len(pairs),'history_audit':au}
                key=str((label,k,hn,mn,ht,dt,sm));out[key]=v
                print('TEMPLATE_PANEL '+name+' '+key+' '+json.dumps({i:z for i,z in v.items() if i!='taxon'},allow_nan=False),flush=True)
        data['panels'][name]=out
        (O/'results.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    print('TEMPLATE_JSON '+json.dumps({**data,'panels':{k:{i:{x:y for x,y in z.items() if x!='taxon'} for i,z in v.items()} for k,v in data['panels'].items()}},allow_nan=False),flush=True)
if __name__=='__main__':main()
