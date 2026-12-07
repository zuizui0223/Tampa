#!/usr/bin/env python3
"""Correct the historical presence-range analysis and test recorded-assessment support."""
import collections as C,importlib.util,json,math
from pathlib import Path
import numpy as np
p=Path(__file__).with_name('305_historical_point_range.py')
spec=importlib.util.spec_from_file_location('historical305',p)
h=importlib.util.module_from_spec(spec);spec.loader.exec_module(h)
m=h.m
O=Path('status_corrected_geography');O.mkdir(exist_ok=True)
SHA='d85b5ebc22397763ebca9eac342c00a7bb7c99bfcb014dd1016efedf754a7f8d'
def status(a):return a.occurrenceStatus.fillna('').astype(str).str.strip().str.lower()
def cohort(a,after=1990,physical=True,geo=False,unc=False):
    s=a.year.between(after,2018)&(a.year==np.floor(a.year))
    if physical:
        for f in h.FLAGS[:2]:s&=a[f].notna()&(a[f]!=-1)
    if geo:s&=a[h.FLAGS[2]].notna()&(a[h.FLAGS[2]]!=-1)
    if unc:s&=a.coordinateUncertaintyInMeters.between(0,1000)
    return a.loc[s]
def cells(a):
    x=a[['acceptedName','region','cx','cy']].drop_duplicates()
    return {(str(s),str(r),int(cx),int(cy)) for s,r,cx,cy in x.itertuples(index=False,name=None)}
def toinc(z,ncell=1):
    c=C.Counter((s,r) for s,r,_,_ in z);d=C.defaultdict(set);e=C.defaultdict(set)
    for (s,r),n in c.items():
        if n>=ncell:d[s].add(r)
    for s,r,x,y in z:e[r].add((x,y))
    return dict(d),{k:len(v) for k,v in e.items()}
def support(a,z,d):
    return {'records':len(a),'status_counts':{str(k):int(v) for k,v in status(a).value_counts().items()},
        'species':len(d),'regions':len({r for x in d.values() for r in x}),'incidences':sum(map(len,d.values())),
        'species_region_cells':len(z),'pooled_cells':len({x[1:] for x in z}),
        'geography_flagged_records':int((a[h.FLAGS[2]]==-1).sum())}
def presence(a,blank=False,ncell=1,**kw):
    x=cohort(a,**kw);x=x.loc[status(x).isin(['present',''] if blank else ['present'])]
    z=cells(x);d,e=toinc(z,ncell)
    return d,e,support(x,z,d)
def prov(a,col,top=25):
    q=a.groupby([col,'_status'],dropna=False,observed=True).size().unstack(fill_value=0)
    q['_total']=q.sum(axis=1);q=q.sort_values('_total',ascending=False)
    return {'groups':len(q),'top':{str(i):{str(k):int(v) for k,v in r.items()} for i,r in q.head(top).iterrows()}}
def assessed(a,unc=False):
    x=cohort(a,unc=unc);x=x.loc[status(x).isin(['present','absent'])].copy()
    x['_status']=status(x);p=cells(x.loc[x._status=='present']);n=cells(x.loc[x._status=='absent'])
    pp={(s,r) for s,r,_,_ in p};nn={(s,r) for s,r,_,_ in n}
    both=pp&nn;reg=C.defaultdict(lambda:C.Counter())
    for s,r in pp|nn:
        reg[r]['assessed']+=1
        reg[r]['present']+=int((s,r) in pp)
        reg[r]['absent_only']+=int((s,r) in nn and (s,r) not in pp)
        reg[r]['mixed']+=int((s,r) in both)
    audit={'records':len(x),'status_counts':{str(k):int(v) for k,v in x._status.value_counts().items()},
       'present_species_region':len(pp),'absent_species_region':len(nn),'mixed_species_region':len(both),
       'assessed_species_region':len(pp|nn),'present_species_region_cell':len(p),'absent_species_region_cell':len(n),
       'mixed_species_region_cell':len(p&n),'fraction_present_cells_mixed':len(p&n)/len(p) if p else None,
       'region':{k:dict(v) for k,v in reg.items()},'dataset':prov(x,'datasetName'),'basis':prov(x,'basisOfRecord'),
       'source_type':prov(x,'sourceType'),'rank':prov(x,'taxonRank')}
    d,_=toinc(p);allowed,_=toinc(p|n)
    return d,allowed,audit
def restricted(d,allowed,reg):
    # Match the positive matrix universe used by 304. Assessed cells constrain destinations.
    species=sorted(d);regions=sorted({r for v in d.values() for r in v})
    if len(species)<2 or len(regions)<3:return {'status':'STOP_small_matrix'}
    ri={r:i for i,r in enumerate(regions)}
    M=np.zeros((len(species),len(regions)),dtype=np.int16);A=np.zeros_like(M,dtype=bool)
    for i,s in enumerate(species):
        M[i,[ri[r] for r in d[s]]]=1
        A[i,[ri[r] for r in allowed[s] if r in ri]]=True
    assert np.all(A[M==1])
    blocks=C.defaultdict(list)
    for j,k in enumerate(regions):
        blocks[(reg[k]['realm'],math.floor(reg[k]['mean_sst']/3),math.floor(reg[k]['seasonality']/3))].append(j)
    realm=np.array([reg[r]['realm'] for r in regions]);xyz=np.array([reg[r]['xyz'] for r in regions])
    D=6371.0088*np.arccos(np.clip(xyz@xyz.T,-1,1));np.fill_diagonal(D,0);D*=realm[:,None]==realm[None,:]
    count=np.zeros(len(species))
    for r in sorted(set(realm)):
        n=M[:,realm==r].sum(1);count+=n*(n-1)/2
    ids=np.flatnonzero((M.sum(1)>=3)&(count>0))
    if len(ids)==0:return {'status':'STOP_no_eligible'}
    def stat(X):
        Z=X[ids].astype(float);return (Z@D*Z).sum(1)/2/count[ids]
    obs=stat(M);all_sims=[];chains=[]
    configs=[]
    for k,cols in sorted(blocks.items()):
        c=np.asarray(cols);ss=[set(np.flatnonzero(M[i,c])) for i in range(len(species))]
        act=[i for i,v in enumerate(ss) if v]
        configs.append((c,ss,act,A[:,c]))
    for seed in (2026120701,2026120702):
        rng=np.random.default_rng(seed)
        work=[(c,[s.copy() for s in ss],act,aa) for c,ss,act,aa in configs];attempts=accepted=0
        def sweep():
            nonlocal attempts,accepted
            for c,ss,act,aa in work:
                if len(c)<2 or len(act)<2:continue
                for _ in act:
                    i,j=rng.choice(act,2,replace=False);x,y=ss[i],ss[j]
                    dx,dy=x-y,y-x
                    if not dx or not dy:continue
                    u=int(rng.choice(sorted(dx)));v=int(rng.choice(sorted(dy)));attempts+=1
                    if not aa[i,v] or not aa[j,u]:continue
                    x.remove(u);x.add(v);y.remove(v);y.add(u);accepted+=1
        for _ in range(100):sweep()
        sim=[]
        for _ in range(199):
            for _ in range(5):sweep()
            X=np.zeros_like(M)
            for c,ss,act,aa in work:
                for i,v in enumerate(ss):
                    if v:X[i,[c[j] for j in v]]=1
                assert np.array_equal(X[:,c].sum(0),M[:,c].sum(0))
                assert np.array_equal(X[:,c].sum(1),M[:,c].sum(1))
            assert np.all(A[X==1]);sim.append(stat(X))
        all_sims.append(np.array(sim));chains.append({'attempts':attempts,'accepted':accepted})
    sims=np.concatenate(all_sims);mu=sims.mean(0);keep=(obs>0)&(mu>0)&(sims.std(0)>1e-7)
    if not keep.any():return {'status':'STOP_no_variable_species','chains':chains,'eligible':len(ids)}
    ids=ids[keep];obs=obs[keep];sims=sims[:,keep];mu=mu[keep];assert (sims>0).all()
    spp=[species[i] for i in ids];gg=[s.split()[0] for s in spp];c=C.Counter(gg)
    w=np.array([1/(len(c)*c[g]) for g in gg]);logratio=np.log(obs/mu);o=float(w@np.log(obs))
    rows=[{'species':s,'genus':g,'log_ratio':float(v),'observed_km':float(a),'expected_km':float(b)}
        for s,g,v,a,b in zip(spp,gg,logratio,obs,mu)]
    return {'status':'estimated','species':len(rows),'genera':len(c),'adequate_support':len(rows)>=10 and len(c)>=5,
       'matrix_species':len(species),'regions':len(regions),'positive_incidence':int(M.sum()),'allowed_incidence':int(A.sum()),
       'equal_genus_ratio':float(np.exp(w@logratio)),'compact':int((logratio<0).sum()),
       'conditional_lower_tail':float((1+(np.log(sims)@w<=o+1e-12).sum())/(len(sims)+1)),
       'chain_ratios':[float(np.exp(w@np.log(obs/sims[i*199:(i+1)*199].mean(0)))) for i in (0,1)],'chains':chains,'rows':rows}
def strip(z):return {k:v for k,v in z.items() if k!='rows'}
def main():
    ranges,src,dis=m.m.m.source_tables();reg,cm,gm=m.m.regions()
    h.CORE=h.CORE+['occurrenceStatus','datasetName','datasetID','basisOfRecord','taxonRank']
    df,meta=h.load();assert meta['sha256']==SHA
    audit={str(k):int(v) for k,v in status(df).value_counts().items()}
    assert audit=={'absent':1479422,'present':158720,'':25213,'unknown':1,'comum':1},audit
    a,qc=h.locate(df,ranges,reg);del df
    out={'source':meta,'point_qc':qc,'source_status_audit':audit,'supersedes':'305 withdrawn as presence-range analysis','panels':{},'assessment':{}}
    def save():
        (O/'results.json').write_text(json.dumps(out,allow_nan=False,indent=2)+'\n')
    for label,kw in [('primary',{}),('1km',{'unc':True}),('three_cells',{'ncell':3}),('2000_plus',{'after':2000}),
        ('all_years',{'after':1663}),('no_physical_flags',{'physical':False}),('geo_pruned',{'geo':True}),
        ('blank_sensitivity',{'blank':True})]:
        d,e,s=presence(a,**kw)
        out['panels'][label]=m.fixed_panel(d,reg)|{'support':s}
        if label=='primary':
            for name,k in [('province',{'province':True}),('effort',{'effort':e}),('bins2',{'width':2}),('bins4',{'width':4})]:
                out['panels']['primary_'+name]=m.fixed_panel(d,reg,**k)|{'support':s}
        print('CORRECTED_PANEL '+label+' '+json.dumps(strip(out['panels'][label]),allow_nan=False),flush=True);save()
    for lab,u in [('primary',False),('1km',True)]:
        d,allowed,au=assessed(a,u);un=out['panels'][lab];z=restricted(d,allowed,reg)
        out['assessment'][lab]={'audit':au,'restricted':z,'common_scored':m.common(un,z)}
        print('ASSESSED_PANEL '+lab+' '+json.dumps({'audit':{k:v for k,v in au.items() if k!='region'},'restricted':strip(z),'common_scored':m.common(un,z)},allow_nan=False),flush=True);save()
    out['pruned_common']=m.common(out['panels']['primary'],out['panels']['geo_pruned'])
    save()
    summary={**out,'panels':{k:strip(v) for k,v in out['panels'].items()},'assessment':{k:{**v,'restricted':strip(v['restricted']),'audit':{i:j for i,j in v['audit'].items() if i!='region'}} for k,v in out['assessment'].items()}}
    print('STATUS_CORRECTED_JSON '+json.dumps(summary,allow_nan=False),flush=True)
if __name__=='__main__':main()
