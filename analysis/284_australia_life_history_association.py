#!/usr/bin/env python3
"""All directly classified Australian taxa: test whether trait distance predicts
richness-conditioned co-occurrence. Trait coding external to outcomes.
Collier et al. 2021, Ecological Indicators 121:107156, Fig. 2,
doi:10.1016/j.ecolind.2020.107156; C=0,C/O=.5,O=1,O/P=1.5,P=2.
No genus extrapolation to unclassified species in primary panel.
"""
import collections as C,importlib.util,itertools,json
from pathlib import Path
import numpy as np
sp=importlib.util.spec_from_file_location('m279',Path(__file__).with_name('279_australia_fixed_richness_null.py'));m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('australia_trait_association');O.mkdir(exist_ok=True)
TRAIT={
145713:('Halophila decipiens',0),208930:('Halophila ovalis',0),374725:('Halophila spinulosa',0),374726:('Halophila tricostata',0),
208924:('Halodule uninervis',.5),495081:('Zostera muelleri',.5),374716:('Syringodium isoetifolium',1),208921:('Cymodocea rotundata',1),
208931:('Thalassia hemprichii',2),208932:('Enhalus acoroides',2)}
# Species identity fixed effects handle taxa with generally high association.
def genus(t):return TRAIT[t][0].split()[0]
def regress(rows,codes):
    taxa=sorted({t for r in rows for t in r[:2]})
    y=np.array([r[2] for r in rows]);X=np.array([[int(t in r[:2]) for t in taxa] for r in rows],float)
    # Intercept lies in span of incidence columns.
    rank=np.linalg.matrix_rank(X)
    if len(y)-rank<5:return None
    P=np.eye(len(y))-X@np.linalg.pinv(X)
    x=np.array([abs(codes[genus(a)]-codes[genus(b)]) for a,b,*_ in rows])
    xr=P@x;yr=P@y
    if xr@xr<1e-10:return None
    slope=float(xr@yr/(xr@xr))
    return slope
def analyze(panel):
    out={};by=C.defaultdict(list)
    for key,z in panel.items():
        a,b=map(int,key.strip('()').split(','))
        if genus(a)==genus(b):continue
        for src,v in z['sources'].items():
            if v['blocks']<3 or v['strata']<5:continue
            e=v['equal_block'];by[src].append((a,b,e['residual_fixed_richness_pp'],e['chain_difference_pp'],v['points']))
    for src,rows in sorted(by.items()):
        genes=sorted({genus(t) for r in rows for t in r[:2]});codes={genus(t):c for t,(_,c) in TRAIT.items() if genus(t) in genes}
        obs=regress(rows,codes)
        row={'pairs':len(rows),'genera':genes,'species':len({t for r in rows for t in r[:2]}),'pair_ledger':[{'species':[TRAIT[a][0],TRAIT[b][0]],'trait_distance':abs(codes[genus(a)]-codes[genus(b)]),'residual_pp':y,'chain_difference_pp':ch,'point_stratum_rows':n} for a,b,y,ch,n in rows],'slope_pp_per_trait_distance':obs}
        if obs is not None and len(genes)>=5:
            perm=[]
            for p in sorted(set(itertools.permutations([codes[g] for g in genes]))):
                s=regress(rows,dict(zip(genes,p)))
                if s is not None:perm.append(s)
            row['label_permutation_n']=len(perm)
            row['descriptive_lower_tail_rank']=float(sum(x<=obs+1e-12 for x in perm)/len(perm))
            row['leave_genus_out']={g:regress([r for r in rows if g not in (genus(r[0]),genus(r[1]))],codes) if len([r for r in rows if g not in (genus(r[0]),genus(r[1]))])>=6 else None for g in genes}
        out[src]=row
    return out
if __name__=='__main__':
    m.selftest()
    d=m.m.acquire();v,a=m.m.audit_clean(d);del d
    assert a['raw_rows']==3286273 and len(v)==123266
    # Verify external exact species names against data before any association.
    names={r['taxon']:r['scientificName'] for r in a['species_names']}
    assert all(names[t]==x[0] for t,x in TRAIT.items())
    m.TARGET=set(itertools.combinations(sorted(TRAIT),2))
    out={'trait_source':'10.1016/j.ecolind.2020.107156 Figure 2','trait_table':TRAIT,'panels':{},'limits':['All directly classified species observed in this source, not all world taxa. C/O midpoint is a descriptive ordinal code, not measured dispersal, dormancy, or growth rate. Within-genus pairs excluded from trait-distance slope; species incidence fixed effects; equal supported pair weight.','Spatial co-occurrence conditioned on richness and marginal occurrence, not causal facilitation or competition. Species-specific habitats, phylogeny, detection and survey structure unresolved. Trait-label permutations across genera are a descriptive reference, not a valid causal or phylogenetically exchangeable significance test. Two chains may not mix fully; report chain difference. Overlap deletion does not prove source independence.']}
    for k,args in {'primary':(.1,0,False),'fine':(.02,0,False),'no_exact_overlap':(.1,0,True)}.items():
        p=m.panel(v,*args);out['panels'][k]={'source_slopes':analyze(p),'all_pairs':p}
    (O/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('TRAIT_ASSOC_JSON '+json.dumps({'trait_table':TRAIT,'panels':{k:{s:{f:x for f,x in z.items() if f!='pair_ledger'} for s,z in p['source_slopes'].items()} for k,p in out['panels'].items()},'limits':out['limits']},allow_nan=False),flush=True)
