#!/usr/bin/env python3
"""Conditional spatial arrangement of grazing signs, and co-occurrence with sexual structures.
Ordinal quadrat adjacency, not metric distances. No causal herbivory or pollination estimate."""
import collections as C,datetime as D,hashlib,io,itertools,json,math,sys,zipfile
from pathlib import Path
import numpy as np
from scipy.optimize import linear_sum_assignment
ARC='c85175d323cecc371328e930a3c84cb4abe1c0f78a4b839aaea97bfdc43a0ed6'
TT='Thalassia testudinum'
def group(a,f):
    d=C.defaultdict(list)
    for r in a:d[f(r)].append(r)
    return d
def mean(x):return float(np.mean(x)) if len(x) else None
def load(p):
    b=Path(p).read_bytes();assert hashlib.sha256(b).hexdigest()==ARC
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        k=[k for k in z.namelist() if Path(k).name=='sgn.json'];assert len(k)==1
        d=json.loads(z.read(k[0]))
    a=d['quadrat_ledger'];assert len(a)==7354
    v=[r for r in a if all(r[x] is not None for x in ('grazing','height','repro'))]
    assert len(v)==6666 and sum(r['repro'] for r in v)==80
    # Source station ID and index must be unique within exact survey. No invented adjacency at gaps.
    assert len({(r['site'],r['station'],r['stamp'],r['quadrat']) for r in v})==len(v)
    return v
def pattern(v):
    v=sorted(v,key=lambda x:x['quadrat']);idx=[r['quadrat'] for r in v]
    g=np.array([r['grazing'] for r in v],int);n=len(g);k=int(g.sum())
    e=np.array([(i,i+1) for i in range(n-1) if idx[i+1]==idx[i]+1],int)
    if n<8 or min(k,n-k)<2 or len(e)<5:return None
    def calc(x):
        z=x[...,e[:,0]];w=x[...,e[:,1]]
        return ((z==0)&(w==0)).sum(-1), (z!=w).sum(-1)
    obs00,obst=calc(g)
    # Exact conditional enumeration of all configurations with the same n,k on observed indices.
    c=list(itertools.combinations(range(n),k));p=np.zeros((len(c),n),int)
    for i,j in enumerate(c):p[i,list(j)]=1
    z,t=calc(p)
    expected=len(e)*(n-k)*(n-k-1)/(n*(n-1));et=len(e)*2*k*(n-k)/(n*(n-1))
    assert abs(z.mean()-expected)<1e-10 and abs(t.mean()-et)<1e-10
    d=v[0];dt=D.date.fromisoformat(d['date']);doy=(D.date(2000,dt.month,dt.day)-D.date(2000,1,1)).days
    return dict(site=d['site'],country=d['country'],station=d['station'],stamp=d['stamp'],date=d['date'],year=dt.year,doy=doy,idx=idx,n=n,k=k,edges=len(e),dominant=sorted({x['dominant'] for x in v}),cover=mean([x['cover'] for x in v]),height=mean([x['height'] for x in v]),repro=mean([x['repro'] for x in v]),positive=sum(x['repro'] for x in v),obs00=int(obs00),expected00=expected,excess00_per_edge=(int(obs00)-expected)/len(e),obs_transition=int(obst),expected_transition=et,excess_transition_per_edge=(int(obst)-et)/len(e),conditional_upper_tail_00=float(np.mean(z>=obs00)),null_configs=len(c))
def summarize(v,fields,seed=20261201):
    if not v:return {'n':0,'sites':0}
    by=group(v,lambda x:x['site']);A=np.array([[mean([r[f] for r in q]) for f in fields] for _,q in sorted(by.items())]);m=A.mean(0);n=len(A)
    out={'n':len(v),'sites':n,'countries':sorted({r['country'] for r in v}),'site_equal':dict(zip(fields,m.tolist())),'site_signs':{f:{'positive':int((A[:,i]>1e-10).sum()),'negative':int((A[:,i]<-1e-10).sum()),'zero':int((np.abs(A[:,i])<=1e-10).sum())} for i,f in enumerate(fields)}}
    if n>=5:
        rng=np.random.default_rng(seed);b=A[rng.integers(n,size=(40000,n))].mean(1);out['conditional_site_bootstrap95']=dict(zip(fields,np.quantile(b,[.025,.975],axis=0).T.tolist()))
    if n>=2:
        l=(A.sum(0)-A)/(n-1);out['leave_site_out_range']={f:[float(l[:,i].min()),float(l[:,i].max())] for i,f in enumerate(fields)}
    return out
def patt_summary(v):
    s=summarize(v,['excess00_per_edge','excess_transition_per_edge'])
    if v:s.update(positive_quadrats=sum(x['positive'] for x in v),positive_surveys=sum(x['positive']>0 for x in v),positive_sites=len({x['site'] for x in v if x['positive']}),n_quadrats=sum(x['n'] for x in v),observed_unmarked_edges=sum(x['obs00'] for x in v),expected_unmarked_edges=sum(x['expected00'] for x in v),survey_upper_tail_le_05=sum(x['conditional_upper_tail_00']<=.05 for x in v))
    return s
def neighbor(a,coverbin):
    # Hold own grazing sign, dominant taxon, same survey, and broad dominant cover bin.
    # Outcome labels exchangeable only as a descriptive reference; no randomization of plants.
    z=[];audit=C.Counter()
    for _,v in group(a,lambda r:(r['site'],r['station'],r['stamp'])).items():
        p={x['quadrat']:x for x in v};q=[]
        for r in v:
            nei=[p[i] for i in (r['quadrat']-1,r['quadrat']+1) if i in p]
            if not nei:continue
            q.append(r|{'neighbor_unmarked':mean([1-x['grazing'] for x in nei]),'degree':len(nei)})
        for k,w in group(q,lambda r:(r['dominant'],r['grazing'],min(4,int(r['cover']//20)) if coverbin else 0)).items():
            pos=[x for x in w if x['repro']];neg=[x for x in w if not x['repro']]
            if not pos or not neg:continue
            audit['positive_with_comparator']+=len(pos)
            # Per-stratum contrast; all recorded positive labels included, no case selection.
            z.append({'site':w[0]['site'],'country':w[0]['country'],'station':w[0]['station'],'stamp':w[0]['stamp'],'own_grazing':k[1],'dominant':k[0],'n':len(w),'pos':len(pos),'delta':mean([x['neighbor_unmarked'] for x in pos])-mean([x['neighbor_unmarked'] for x in neg]),'pos_neighbor':mean([x['neighbor_unmarked'] for x in pos]),'neg_neighbor':mean([x['neighbor_unmarked'] for x in neg]),'cover_delta':mean([x['cover'] for x in pos])-mean([x['cover'] for x in neg]),'degree_delta':mean([x['degree'] for x in pos])-mean([x['degree'] for x in neg])})
    out={}
    for label,v in [('all',z),('own_grazed',[x for x in z if x['own_grazing']]),('own_ungrazed',[x for x in z if not x['own_grazing']]),('TT_dominant',[x for x in z if x['dominant']==TT])]:
        out[label]=summarize(v,['delta','pos_neighbor','neg_neighbor','cover_delta','degree_delta'])|{'positive_quadrats':sum(x['pos'] for x in v),'comparison_quadrats':sum(x['n'] for x in v)}
    return out,z
def pair_patterns(p,daylim,coverlim):
    # Same station and dominant taxon, same sampled index set and exact count of marks.
    # Different years, same season; high > expected 00 links vs low <= expected.
    by=group([r for r in p if len(r['dominant'])==1],lambda r:(r['site'],r['station'],r['dominant'][0],tuple(r['idx']),r['k']))
    out=[]
    for _,v in sorted(by.items()):
        low=[r for r in v if r['excess00_per_edge']<=1e-12];high=[r for r in v if r['excess00_per_edge']>1e-12]
        if not low or not high:continue
        co=np.full((len(low),len(high)),np.inf)
        for i,x in enumerate(low):
            for j,y in enumerate(high):
                day=min(abs(x['doy']-y['doy']),366-abs(x['doy']-y['doy']));dc=abs(x['cover']-y['cover'])
                if x['year']!=y['year'] and day<=daylim and (coverlim is None or dc<=coverlim):
                    co[i,j]=day/daylim+(dc/coverlim if coverlim is not None else 0)
        pen=(len(low)+len(high)+1)*3
        i,j=linear_sum_assignment(np.c_[np.where(np.isfinite(co),co,2*pen),np.full((len(low),len(low)),pen)])
        for a,b in zip(i,j):
            if b<len(high) and np.isfinite(co[a,b]):
                x,y=low[a],high[b];out.append({'site':x['site'],'country':x['country'],'low':x,'high':y,'repro_delta':y['repro']-x['repro'],'height_delta':y['height']-x['height'],'cover_delta':y['cover']-x['cover'],'clumping_delta':y['excess00_per_edge']-x['excess00_per_edge']})
    return out
def between_station(a):
    # A/B/C are permanent shore-to-deep cross transects, not equal distances.
    # Same site/calendar day, exactly one timestamp per station, >=8 valid quadrats per station.
    # Require all three stations and variation in signs. Conditional fixed-total benchmark.
    out=[];qc=C.Counter()
    for k,v in group(a,lambda r:(r['site'],r['date'])).items():
        g=group(v,lambda r:r['station'])
        if len(g)!=3 or any(len({r['stamp'] for r in w})!=1 for w in g.values()):qc['not_three_single_surveys']+=1;continue
        n=np.array([len(w) for _,w in sorted(g.items())]);K=np.array([sum(r['grazing'] for r in w) for _,w in sorted(g.items())]);N=int(n.sum());total=int(K.sum())
        if min(n)<8 or min(total,N-total)<2:qc['coverage_or_no_variation']+=1;continue
        p=total/N
        obs=float(np.sum((K-n*p)**2/n));ex=p*(1-p)*N/(N-1)*2
        # Exact multivariate hypergeometric distribution conditional on total signs.
        a0=[];ws=[]
        for i in range(n[0]+1):
            for j in range(n[1]+1):
                h=total-i-j
                if 0<=h<=n[2]:
                    ks=np.array([i,j,h]);a0.append(float(np.sum((ks-n*p)**2/n)))
                    ws.append(math.prod(math.comb(int(ni),int(ki)) for ni,ki in zip(n,ks))/math.comb(N,total))
        assert abs(sum(ws)-1)<1e-10 and abs(np.dot(a0,ws)-ex)<1e-10
        out.append({'site':k[0],'country':v[0]['country'],'date':k[1],'n':n.tolist(),'marks':K.tolist(),'p':p,'observed':obs,'expected':ex,'excess':obs-ex,'upper_tail':float(np.sum(np.asarray(ws)[np.asarray(a0)>=obs-1e-12])),'positive':sum(r['repro'] for r in v)})
    s=summarize(out,['excess']);s.update(qc=dict(qc),positive_quadrats=sum(r['positive'] for r in out),positive_site_days=sum(r['positive']>0 for r in out),upper_tail_le_05=sum(r['upper_tail']<=.05 for r in out))
    return s,out
def main():
    a=load(sys.argv[1]);p={}
    for label,v in [('all',a),('TT_dominant',[x for x in a if x['dominant']==TT]),('single_TT',[x for x in a if x['single_taxon'] and x['dominant']==TT])]:
        z=[r for q in group(v,lambda r:(r['site'],r['station'],r['stamp'])).values() if (r:=pattern(q)) is not None]
        p[label]=z
    panels={k:{'eligible':patt_summary(v),'full12':patt_summary([r for r in v if r['n']==12]),'one_dominant':patt_summary([r for r in v if len(r['dominant'])==1])} for k,v in p.items()}
    pair={};pl={}
    for label,v in [('all_one_dominant',p['all']),('TT',p['TT_dominant']),('single_TT',p['single_TT'])]:
        for name,dc,dd in [('primary',15,45),('no_cover',None,45),('narrow_season',15,30)]:
            z=pair_patterns(v,dd,dc);k=label+'|'+name;pl[k]=z;pair[k]=summarize(z,['repro_delta','height_delta','cover_delta','clumping_delta'])|{'positive_quadrats':sum(r['low']['positive']+r['high']['positive'] for r in z),'positive_sites':len({r['site'] for r in z if r['low']['positive']+r['high']['positive']})}
    ns,nl=neighbor(a,True);nu,nul=neighbor(a,False)
    bs,bl=between_station(a);bt,btl=between_station([r for r in a if r['dominant']==TT])
    res={'source_archive':ARC,'quadrat_n':len(a),'repro_positive':sum(r['repro'] for r in a),'within_transect':panels,'equal_mark_count_year_pairs':pair,'local_reproduction_neighbor_cover20':ns,'local_reproduction_neighbor_no_cover':nu,'between_station_all':bs,'between_station_TT':bt,'ledger':{'patterns':p,'pairs':pl,'neighbors_cover20':nl,'neighbors_no_cover':nul,'between_all':bl,'between_TT':btl},'limits':['This is a new exploratory comparison on the previously analyzed Caribbean source. The manual orders quadrats along a 50m cross-transect using preset distances; table has indices only, no actual inter-quadrat distance or historical protocol confirmation. Only consecutive recorded original indices count as links. Missing/excluded positions break links. Not a patch area, continuity at unsampled locations or a mapped refuge.','The binary grazing sign does not measure intensity, time since feeding, herbivore identity or absence of previous herbivory. Conditional reference permutes signs at fixed observed counts, ignores habitat differences among positions; departures show spatial structure relative to that reference, not causal aggregation or animal behavior.','Primary n>=8, both signs >=2, >=5 adjacent index edges; full12 and dominant-taxon sensitivities. Across A/B/C stations require exactly one survey per station/day and >=8 valid quadrats each; fixed total count hypergeometric benchmark ignores depth heterogeneity. No physical distances between stations.','Site-equal means and site bootstrap conditional on observed sites, not regional random sampling. Reproduction presence sparse. Matching different years on exact observed indices and sign count, station/taxon/season and cover does not create independent treatments. Local neighbor contrast conditions on own sign and dominant taxon (optional 20pp cover bin); reverse causation and habitat remain. No inference from all-zero reproductive panels.','No floral elevation, pollen movement, seed production, recruitment or direct pollination endpoint. No new evidence of causal reproductive refuge, no meta-analysis. Main/TNC unchanged.']}
    Path(sys.argv[2]).write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
    print('SPATIAL_GRAZE '+json.dumps({k:v for k,v in res.items() if k!='ledger'},allow_nan=False))
if __name__=='__main__':main()
