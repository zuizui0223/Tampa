#!/usr/bin/env python3
"""Same mixed sample matched to both constituent single-named-species contexts.
Response-open follow-up. Exact disjoint minimum-cost maximum-cardinality flow."""
import collections as C,csv,hashlib,io,importlib.util,itertools,json,math,sys,zipfile
from pathlib import Path
import numpy as np,networkx as nx
p=Path(__file__).with_name('274_florida_plant_fauna_macro.py')
s=importlib.util.spec_from_file_location('m274',p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
ARC='16be9780630b1f21f79471154935a32c3d50eeaee06a06d0675c146c339669d4'
H={'seine':'a5a9c029ba082435ec3b2ccc7bb0480ef29e5b74435ba300364562617c8b2f1c','trawl':'9b4897fb667d904e5be91322ab9152e6fc5309dbd5a0cc7ba39f822a7ac157ae','plants':'b6a8d53c50ea0cf2af8818b11f0e37153753b0f7f373ae08dc6dd4cfae197430'}
def load(path):
    b=Path(path).read_bytes();assert hashlib.sha256(b).hexdigest()==ARC
    raw={}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        for k,(n,blob) in m.SRC.items():
            ns=[x for x in z.namelist() if Path(x).name==n];assert len(ns)==1
            r=z.read(ns[0]);assert hashlib.sha256(r).hexdigest()==H[k]
            raw[k]=list(csv.DictReader(io.StringIO(r.decode('utf-8-sig'))))
    return raw
def pairs(a,ij,coverlim,depthlim,distlim,season=False,sat=False):
    # Shared mixed sample with EXACTLY two of three named species. No other detected taxa inferred.
    i,j=ij
    a=[r for r in a if (not sat or r['cover']==100)]
    d=m.group(a,lambda r:(r['prefix'],r['gear'],r['year'],(r['month']-1)//3 if season else r['month'],tuple(r['sed'])))
    out=[]
    for key,v in d.items():
        x=[r for r in v if r['n']==1 and r['sp'][i]];y=[r for r in v if r['n']==1 and r['sp'][j]];z=[r for r in v if r['n']==2 and r['sp'][i] and r['sp'][j]]
        if not x or not y or not z:continue
        def edges(a,b):
            dc=np.abs(np.array([r['cover'] for r in a])[:,None]-np.array([r['cover'] for r in b])[None,:])
            dd=np.abs(np.array([r['depth'] for r in a])[:,None]-np.array([r['depth'] for r in b])[None,:])
            di=m.hav(a,b)
            ok=(dc<=coverlim)&(dd<=depthlim)&(di<=distlim)
            co=dc/coverlim+dd/depthlim+di/distlim
            return ok,co,di
        ok1,co1,di1=edges(x,z);ok2,co2,di2=edges(z,y)
        if not ok1.any() or not ok2.any():continue
        G=nx.DiGraph();G.add_nodes_from(['S','T'])
        for a0 in range(len(x)):G.add_edge('S',('x',a0),capacity=1,weight=0)
        for c0 in range(len(y)):G.add_edge(('y',c0),'T',capacity=1,weight=0)
        for b0 in range(len(z)):G.add_edge(('zi',b0),('zo',b0),capacity=1,weight=0)
        for a0,b0 in zip(*np.nonzero(ok1)):G.add_edge(('x',int(a0)),('zi',int(b0)),capacity=1,weight=int(round(100000*co1[a0,b0])))
        for b0,c0 in zip(*np.nonzero(ok2)):G.add_edge(('zo',int(b0)),('y',int(c0)),capacity=1,weight=int(round(100000*co2[b0,c0])))
        F=nx.max_flow_min_cost(G,'S','T')
        for a0 in range(len(x)):
            bs=[b for b,f in F[('x',a0)].items() if f]
            if not bs:continue
            assert len(bs)==1 and bs[0][0]=='zi';b0=bs[0][1]
            cs=[c for c,f in F[('zo',b0)].items() if f];assert len(cs)==1 and cs[0][0]=='y';c0=cs[0][1]
            A,Z,B=x[a0],z[b0],y[c0]
            out.append({'prefix':A['prefix'],'year':A['year'],'month':[A['month'],Z['month'],B['month']],'ids':[A['id'],Z['id'],B['id']],'species':[m.SPECIES[i],m.SPECIES[j]],'single_i_y':A['y'],'mixed_y':Z['y'],'single_j_y':B['y'],'mixed_minus_i':Z['y']-A['y'],'mixed_minus_j':Z['y']-B['y'],'j_minus_i':B['y']-A['y'],'mixed_minus_single_mean':Z['y']-(A['y']+B['y'])/2,'mixed_minus_best_observed_single':Z['y']-max(A['y'],B['y']),'covers':[A['cover'],Z['cover'],B['cover']],'depths':[A['depth'],Z['depth'],B['depth']],'distance_to_mix':[float(di1[a0,b0]),float(di2[b0,c0])]})
    assert len({x for r in out for x in r['ids']})==3*len(out)
    return out
def summ(v):
    if not v:return {'triplets':0,'prefixes':0}
    fs=['mixed_minus_i','mixed_minus_j','j_minus_i','mixed_minus_single_mean','mixed_minus_best_observed_single','single_i_y','mixed_y','single_j_y']
    g=m.group(v,lambda r:r['prefix']);A=np.array([[m.mean([r[f] for r in z]) for f in fs] for k,z in sorted(g.items())])
    a={'triplets':len(v),'prefixes':len(g),'triplet_equal':{k:m.mean([r[k] for r in v]) for k in fs},'prefix_equal':dict(zip(fs,A.mean(0).tolist())),'prefix_counts':{k:len(z) for k,z in sorted(g.items())},'prefix_results':{k:dict(zip(fs,x.tolist())) for k,x in zip(sorted(g),A)},'mean_covers':np.mean([r['covers'] for r in v],0).tolist(),'mean_distance':np.mean([r['distance_to_mix'] for r in v],0).tolist(),'above_both_observed_singles':sum(r['mixed_y']>max(r['single_i_y'],r['single_j_y']) for r in v)}
    if len(g)>=5:
        rng=np.random.default_rng(20261201);b=A[rng.integers(len(g),size=(30000,len(g)))].mean(1)
        a['conditional_prefix_bootstrap95']=dict(zip(fs,np.quantile(b,[.025,.975],axis=0).T.tolist()))
    return a
def main():
    raw=load(sys.argv[1]);o={};ledger={}
    for gear in ('seine','trawl'):
        a,q=m.clean(raw[gear]);assert len(a)==(4341 if gear=='seine' else 779)
        z={}
        for i,j in itertools.combinations(range(3),2):
            name=m.SPECIES[i]+'+'+m.SPECIES[j]
            z[name]={}
            for label,c,d,l,season,sat in [('primary',10,.25,10,False,False),('broad',20,.5,20,False,False),('same_year_quarter',10,.25,10,True,False),('full_cover',10,.25,10,False,True)]:
                v=pairs(a,(i,j),c,d,l,season,sat);z[name][label]=summ(v);ledger[gear+'|'+name+'|'+label]=v
        o[gear]=z
    # Source Region is available only in plant-table exact matched subset; map code vs source name.
    rawplant=raw['plants'];mapping={}
    for k,v in m.group(rawplant,lambda r:r['Reference'][:3]).items():
        mapping[k]=dict(C.Counter(r['Region'] for r in v))
    out={'source_archive':ARC,'panels':o,'prefix_region_mapping_from_plant_table':mapping,'limits':['Posthoc after initial paired results; only co-occurrence of exactly two of three named grass flags, not all species. Same mixed sample linked to both constituent single-named-species samples via max-flow min-cost with distinct samples, matching each constituent separately to mixed. Singles not directly matched to one another beyond shared stratum and mixed-neighbor bounds. No response used in matching.','Broad and calendar-quarter sensitivity deliberately relax conditions; they are not independent confirmation. Equal prefix weights sparse. Mixed-minus-best-observed-single statistic compares to noisy realized maximum, downward selection bias; not transgressive overyielding or a causal complementarity metric. Report support before claims.','Richness differences reflect habitat, local fauna sampling, catchability, other species, plant arrangement and unmeasured confounding. No causal substitution, animal guild or reproductive outcome. Source Region field audit describes prefix labels, no inferred geography for unmatched records.']}
    Path(sys.argv[2]).write_text(json.dumps(out|{'ledger':ledger},indent=2,allow_nan=False)+'\n');print('TRIPLET_JSON '+json.dumps(out,allow_nan=False))
if __name__=='__main__':main()
