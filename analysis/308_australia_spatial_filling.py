#!/usr/bin/env python3
"""Multi-grain spatial filling at equal recorded point prevalence (IMOS).
Only aggregate results, no individual point records redistributed.
"""
import collections as C,importlib.util,itertools,json,math,hashlib
from pathlib import Path
import numpy as np
sp=importlib.util.spec_from_file_location('a276',Path(__file__).with_name('276_australia_point_turnover.py'))
m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('australia_spatial_filling');O.mkdir(exist_ok=True)
TRAIT={145713:('Halophila decipiens',0),208930:('Halophila ovalis',0),374725:('Halophila spinulosa',0),374726:('Halophila tricostata',0),
208924:('Halodule uninervis',.5),495081:('Zostera muelleri',.5),374716:('Syringodium isoetifolium',1),208921:('Cymodocea rotundata',1),
208931:('Thalassia hemprichii',2),208932:('Enhalus acoroides',2)}
DRAWS=64
def null_occ(T,N,k):
    T=np.asarray(T,dtype=float);p=np.ones_like(T)
    for j in range(k):p*=np.maximum(0,N-T-j)/(N-j)
    return 1-p
def selftest():
    assert np.allclose(null_occ([0,1,12],12,3),[0,.25,1])
    assert abs(float(null_occ(6,12,3))-(1-math.comb(6,3)/math.comb(12,3)))<1e-12
def panels(v,degree,k,offset=0,exclude=False):
    dup=C.defaultdict(set)
    if exclude:
        for (src,x,y,yr,mo),p,s in v:dup[(x,y,yr,mo)].add(src)
    by=C.defaultdict(lambda:C.defaultdict(list))
    for (src,x,y,yr,mo),p,s in v:
        if exclude and len(dup[(x,y,yr,mo)])>1:continue
        by[(src,yr,mo,p)][(math.floor(x/degree+offset),math.floor(y/degree+offset))].append(s)
    out=[];audit=C.Counter()
    for key,cells in sorted(by.items()):
        cells=[c for _,c in sorted(cells.items()) if len(c)>=10]
        Cn=len(cells)
        if Cn<6:continue
        src,yr,mo,p=key;ix={t:j for j,t in enumerate(p)}
        X=[]
        for c in cells:
            x=np.zeros((len(c),len(p)),np.int8)
            for i,s in enumerate(c):
                for t in s:x[i,ix[t]]=1
            X.append(x)
        preval=np.mean([x.mean(axis=0) for x in X],axis=0)
        detections=sum(x.sum(axis=0) for x in X);n=sum(len(x) for x in X)
        ok=(preval>=.05-1e-12)&(preval<=.95+1e-12)&(detections>=5)&(n-detections>=5)
        if not ok.any():continue
        seed=int.from_bytes(hashlib.sha256(repr((key,degree,k,offset)).encode()).digest()[:8],'little')
        rng=np.random.default_rng(seed)
        sampled=[]
        for x in X:
            inds=np.argpartition(rng.random((DRAWS,len(x))),k-1,axis=1)[:,:k]
            sampled.append(x[inds][:,:,ok].sum(axis=1))
        a=np.stack(sampled,axis=1)
        T=a.sum(axis=1);occupied=(a>0).sum(axis=1);N=Cn*k
        e=null_occ(T,N,k);o=occupied/Cn
        cond=np.divide(T,k*occupied,out=np.zeros_like(T,dtype=float),where=occupied>0)
        for j,t in enumerate(np.array(p)[ok]):
            if not (T[:,j]>0).all():audit['some_draws_zero']+=1
            out.append({'key':key,'taxon':int(t),'cells':Cn,'points':n,'prevalence':float(preval[ix[int(t)]]),
                'rarefied_prevalence':float((T[:,j]/N).mean()),'observed_filling':float(o[:,j].mean()),
                'expected_filling':float(e[:,j].mean()),'deficit':float((e[:,j]-o[:,j]).mean()),
                'conditional_local_prevalence':float(cond[:,j].mean())})
        audit['strata']+=1;audit['stratum_cells']+=Cn;audit['stratum_points']+=n
    return out,dict(audit)
def aggregate(rows,field):
    d=C.defaultdict(lambda:C.defaultdict(list))
    for r in rows:d[r['key'][0]][r['key']].append(r[field])
    s={k:{'strata':len(z),'rows':sum(map(len,z.values())),'mean':float(np.mean([np.mean(v) for v in z.values()]))} for k,z in sorted(d.items())}
    a=[v['mean'] for v in s.values()]
    return {'sources':len(s),'equal_source_mean':float(np.mean(a)) if a else None,'positive_sources':sum(x>0 for x in a),'source_results':s}
def traits(rows,tol,omit=None):
    by=C.defaultdict(list)
    for r in rows:
        t=r['taxon']
        if t in TRAIT and TRAIT[t][0].split()[0]!=omit:by[r['key']].append(r)
    pairs=[]
    for key,rs in by.items():
        for a,b in itertools.combinations(rs,2):
            t,u=a['taxon'],b['taxon'];n,c=TRAIT[t];m,d=TRAIT[u]
            if n.split()[0]==m.split()[0] or c==d or abs(a['prevalence']-b['prevalence'])>tol+1e-12:continue
            if c>d:a,b=b,a;t,u=u,t;c,d=d,c
            pairs.append({'key':key,'fast':t,'slow':u,'difference':a['deficit']-b['deficit'],
               'prevalence_difference':a['prevalence']-b['prevalence'],'trait_distance':d-c})
    if not pairs:return {'pairs':0,'sources':0,'adequate_support':False}
    taxa={r[k] for r in pairs for k in ('fast','slow')}
    genera={TRAIT[t][0].split()[0] for t in taxa}
    o=aggregate(pairs,'difference')
    paird=C.defaultdict(list)
    for r in pairs:paird[(r['fast'],r['slow'])].append(r)
    return o|{'pairs':len(pairs),'species':len(taxa),'genera':len(genera),'adequate_support':o['sources']>=3 and len(genera)>=5,
        'prevalence_balance':aggregate(pairs,'prevalence_difference')['equal_source_mean'],
        'pair_results':{TRAIT[t][0]+' | '+TRAIT[u][0]:aggregate(z,'difference') for (t,u),z in sorted(paird.items())}}
def summarize(rows,audit):
    fields=['rarefied_prevalence','observed_filling','expected_filling','deficit','conditional_local_prevalence']
    species=sorted({r['taxon'] for r in rows})
    return {'audit':audit,'species':len(species),'taxon_stratum_rows':len(rows),
        'metrics':{f:aggregate(rows,f) for f in fields},
        'taxon':{str(t):aggregate([r for r in rows if r['taxon']==t],'deficit') for t in species},
        'trait':{str(t):traits(rows,t) for t in (.025,.05,.10)},
        'trait_omit_genus':{g:traits(rows,.05,g) for g in sorted({x[0].split()[0] for x in TRAIT.values()})}}
def compact(z):
    def slim(t):return {k:v for k,v in t.items() if k!='pair_results'}
    return {k:v for k,v in z.items() if k not in ('taxon','trait','trait_omit_genus')}|{'trait':{k:slim(v) for k,v in z['trait'].items()},'trait_omit_genus':{k:slim(v) for k,v in z['trait_omit_genus'].items()}}
def main():
    selftest();d=m.acquire();visits,a=m.audit_clean(d);del d
    assert a['raw_rows']==3286273 and len(visits)==123266, (a['raw_rows'],len(visits))
    names={r['taxon']:r['scientificName'] for r in a['species_names']}
    assert all(names.get(t)==x[0] for t,x in TRAIT.items())
    configs={'primary':(.5,5,0,False),'fine':(.1,5,0,False),'coarse':(1.,5,0,False),'k10':(.5,10,0,False),
        'shifted':(.5,5,.5,False),'no_exact_overlap':(.5,5,0,True)}
    out={};led={}
    for label,args in configs.items():
        r,au=panels(visits,*args);led[label]=r;out[label]=summarize(r,au)
        print('FILLING_PANEL '+label+' '+json.dumps(compact(out[label]),allow_nan=False),flush=True)
    common=set.intersection(*[{(r['key'],r['taxon']) for r in led[x]} for x in ('primary','fine','coarse')])
    for label in ('primary','fine','coarse'):
        r=[z for z in led[label] if (z['key'],z['taxon']) in common];out['common_'+label]=summarize(r,{'common_taxon_strata':len(common)})
    result={'source_audit':a,'taxon_names':names,'trait_table':TRAIT,'panels':out,'limits':['Species with mean full-cell prevalence .05–.95; same assessed panel, source, year and month; k sampled points per cell, fixed observed detected-point count in reference. Not equal-area cells, true absence or actual range area.','Spatial concentration deficit relative to homogeneous exchangeability; habitat heterogeneity, detection, survey structure and spatial dependence remain. No causal interaction or dispersal effect. Conditional local prevalence averages zero for zero-detection draws, which are counted.','Trait contrasts match observed prevalence rather than latent abundance; overlapping strata/sources not independent, no phylogenetic causality. Across-scale common taxa/strata not identical point footprints.']}
    (O/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False,default=str)+'\n')
    print('FILLING_JSON '+json.dumps({'panels':{k:compact(v) for k,v in out.items()},'raw_rows':a['raw_rows'],'eligible_visits':len(visits),'limits':result['limits']},allow_nan=False),flush=True)
if __name__=='__main__':main()
