#!/usr/bin/env python3
"""Response-open diagnostic: separate occupancy concentration and residual species
pair association after fixing each sample's observed richness and species totals.
IMOS CC BY-NC 4.0. No causal interpretation; no raw sample records published."""
import collections as C, functools, importlib.util, itertools, json, math
from pathlib import Path
import numpy as np
p=Path(__file__).with_name('276_australia_point_turnover.py')
sp=importlib.util.spec_from_file_location('m276',p);m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('australia_conditional');O.mkdir(exist_ok=True)
TARGET={(208924,208930),(208924,208931),(208930,208931)}
@functools.lru_cache(maxsize=200000)
def choices(mask,k):
    bits=[1<<i for i in range(mask.bit_length()) if mask&(1<<i)]
    return tuple(sum(s) for s in itertools.combinations(bits,k))
def sweep(a,rng):
    ix=rng.permutation(len(a));u=rng.random(len(a)//2)
    for j in range(len(u)):
        i,h=int(ix[2*j]),int(ix[2*j+1])
        x,y=a[i],a[h];shared=x&y;diff=x^y
        k=(x&diff).bit_count()
        if k==0 or k==diff.bit_count():continue
        opts=choices(diff,k);z=opts[int(u[j]*len(opts))]
        a[i]=shared|z;a[h]=shared|(diff^z)
def countjoint(a,pairs):
    # exact integer counts for target combinations; a list of Python bit masks
    x=np.asarray(a,dtype=np.int64)
    return np.array([np.count_nonzero((x&mask)==mask) for mask in pairs],float)
def margins(a,n):
    return [x.bit_count() for x in a],tuple(sum(bool(x&(1<<j)) for x in a) for j in range(n))
def null(a,pairs,n,seed,burn=16,draws=16,gap=3):
    pre=margins(a,n);means=[]
    for c in range(2):
        z=a.copy();rng=np.random.default_rng(seed+c)
        for _ in range(burn):sweep(z,rng)
        acc=[]
        for _ in range(draws):
            for __ in range(gap):sweep(z,rng)
            acc.append(countjoint(z,pairs))
        assert margins(z,n)==pre
        means.append(np.mean(acc,axis=0))
    return means[0],means[1]
def selftest():
    a=[3]*5+[0]*5+[5]*5+[6]*5
    pre=margins(a,3)
    z=a.copy();r=np.random.default_rng(2)
    for _ in range(40):sweep(z,r)
    assert margins(z,3)==pre
    n1,n2=null([3]*10+[0]*10,[3],2,1,2,2,1)
    assert n1[0]==n2[0]==10
def agg(v):
    # n, observed, column-only expected, occupied-only expected, two chain expectations
    a=np.array(v,float);n=a[:,0].sum();s=a[:,1:].sum(0)
    obs,e,occ,c1,c2=s;fixed=(c1+c2)/2
    return {'strata':len(v),'points':int(n),'observed':int(obs),'expected_independent':float(e),'expected_occupied_only':float(occ),'expected_fixed_richness':float(fixed),
      'excess_independent_pp':float(100*(obs-e)/n),'occupancy_concentration_component_pp':float(100*(occ-e)/n),
      'residual_within_occupied_pp':float(100*(obs-occ)/n),'residual_fixed_richness_pp':float(100*(obs-fixed)/n),
      'chain_difference_pp':float(100*(c1-c2)/n)}
def panel(visits,degree,offset,exclude_overlap=False):
    # overlap is exact same position/date across different source datasets,
    # even if lists differ. Exclusion is conservative, not proof of independence.
    names=C.defaultdict(set)
    for (src,x,y,yr,mo),p,s in visits:names[(x,y,yr,mo)].add(src)
    d=C.defaultdict(list)
    for (src,x,y,yr,mo),p,s in visits:
        if exclude_overlap and len(names[(x,y,yr,mo)])>1:continue
        d[(src,yr,mo,p,math.floor(x/degree+offset),math.floor(y/degree+offset))].append((x,y,s))
    led=C.defaultdict(list)
    for k,v in sorted(d.items()):
        src,yr,mo,p,gx,gy=k;n=len(v)
        if n<20:continue
        ix={t:i for i,t in enumerate(p)}
        targets=[(t,(1<<ix[t[0]])|(1<<ix[t[1]])) for t in sorted(TARGET) if set(t)<=set(p)]
        if not targets:continue
        a=[sum(1<<ix[t] for t in s) for x,y,s in v];occ=sum(x!=0 for x in a)
        if not occ:continue
        _,col=margins(a,len(p))
        zz=[]
        for t,mask in targets:
            i,j=map(ix.get,t);e=col[i]*col[j]/n
            if min(e,col[i]-e,col[j]-e,n-col[i]-col[j]+e)<2:continue
            zz.append((t,mask,e,col[i]*col[j]/occ))
        if not zz:continue
        masks=[z[1] for z in zz];obs=countjoint(a,masks)
        # Two independent chains; fixed richness and column margins checked.
        c1,c2=null(a,masks,len(p),20261202+2*len(led)+2*sum(len(x) for x in led.values()))
        block=(math.floor(np.mean([x for x,y,s in v])),math.floor(np.mean([y for x,y,s in v])))
        for j,(t,mask,e,ec) in enumerate(zz):led[(t,src,block)].append((n,obs[j],e,ec,c1[j],c2[j]))
    pairs=C.defaultdict(dict)
    group=C.defaultdict(list)
    for (t,src,block),v in led.items():group[(t,src)].append((block,v))
    for (t,src),blocks in group.items():
        z=agg([r for b,v in blocks for r in v]);ss=[agg(v) for b,v in blocks]
        z['blocks']=len(ss)
        keys=['excess_independent_pp','occupancy_concentration_component_pp','residual_within_occupied_pp','residual_fixed_richness_pp','chain_difference_pp']
        z['equal_block']={k:float(np.mean([b[k] for b in ss])) for k in keys}
        if len(ss)>=5:
            rng=np.random.default_rng(1);a=np.array([b['residual_fixed_richness_pp'] for b in ss])
            b=a[rng.integers(len(a),size=(20000,len(a)))].mean(1)
            z['conditional_block_bootstrap95_fixed_richness']=np.quantile(b,[.025,.975]).tolist()
        pairs[str(t)][src]=z
    out={}
    for t,ss in pairs.items():
        elig={k:v for k,v in ss.items() if v['blocks']>=3 and v['strata']>=5}
        out[t]={'sources':ss,'eligible_sources':len(elig),'equal_eligible_source':{k:float(np.mean([v['equal_block'][k] for v in elig.values()])) for k in next(iter(elig.values()))['equal_block']} if elig else {}}
    return out
if __name__=='__main__':
    selftest();d=m.acquire();v,a=m.audit_clean(d);del d
    assert a['raw_rows']==3286273 and a['visits_two_or_more_explicit_species']==123266, 'Source drift; review before comparing'
    key=C.defaultdict(set)
    for (src,x,y,yr,mo),p,s in v:key[(x,y,yr,mo)].add(src)
    overlap=sum(len(z)>1 for z in key.values())
    o={'audit':{'visits':len(v),'shared_exact_location_month_keys':overlap,'source_visits_at_shared_keys':sum(len(z) for z in key.values() if len(z)>1)},'panels':{},'limits':['Three pairs selected after previous results, exploratory rather than confirmatory. Exact row richness and column frequencies conserved by Curveball trades; two chains with 16 burn sweeps and 16 draws each, 3 sweeps between draws. Agreement is a diagnostic, not proof of mixing.','Occupancy-only expectation is n_i*n_j/n_occupied; its difference from n_i*n_j/n is a mechanical concentration term, not causal habitat mediation. Fixed-richness null conditions on observed richness (which may itself be affected by interactions), not a causal estimand.','Any residual species association may reflect species-specific abiotic habitat, detection or spatial structure. Overlapping source labels not independent evidence. Exact location-month overlap exclusion does not remove all possible shared surveys. Block bootstrap conditional on observed blocks, not independent global replication.']}
    for k,args in {'primary':(.1,0,False),'fine':(.02,0,False),'primary_remove_exact_overlap':(.1,0,True)}.items():
        o['panels'][k]=panel(v,*args)
        print('CONDITIONAL_PANEL '+k+' '+json.dumps(o['panels'][k],allow_nan=False),flush=True)
    (O/'results.json').write_text(json.dumps(o,indent=2,allow_nan=False)+'\n')
    print('CONDITIONAL_JSON '+json.dumps(o,allow_nan=False),flush=True)
