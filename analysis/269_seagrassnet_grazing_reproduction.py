#!/usr/bin/env python3
"""Same-station/time, same dominant species grazing contrasts in Caribbean SeagrassNet.
One quadrat-visit, not one species row. Binary observation of flowers/fruits, not fecundity.
"""
import collections as C,csv,datetime as D,hashlib,io,json,math,sys,zipfile
from pathlib import Path
import numpy as np
from scipy.optimize import linear_sum_assignment
ARC='46b87019eba2e9338733a03ddb470f2b483ba0a319eb8a17aff1c013f3c30327'
RAW='4555d9db45e46da004cd74a0cd04b176434793df87459392b8e458f8f616959a'
GRASS={'Thalassia testudinum','Halophila baillonis','Syringodium filiforme','Halodule wrightii','Halophila decipiens'}
TT='Thalassia testudinum'
def sha(b):return hashlib.sha256(b).hexdigest()
def mean(a):return float(np.mean(a)) if len(a) else None
def group(a,k):
    d=C.defaultdict(list)
    for x in a:d[k(x)].append(x)
    return d
def num(v):
    try:x=float(v);return x if math.isfinite(x) else None
    except (ValueError,TypeError):return None
def load(path):
    b=Path(path).read_bytes();assert sha(b)==ARC
    with zipfile.ZipFile(io.BytesIO(b)) as z:raw=z.read(next(k for k in z.namelist() if Path(k).name=='original.tsv'))
    assert sha(raw)==RAW
    rr=list(csv.reader(io.StringIO(raw.decode('utf-8-sig').split('*/',1)[1].strip('\r\n')),delimiter='\t'));h=rr[0]
    assert len(rr)==12878 and len(h)==21 and h[14:18]==['Seagr cov [%]','Canopy h [cm]','Sexual reprod','Grazing evidence']
    by=group(rr[1:],lambda x:tuple(x[i] for i in (5,7,8,9,10)));assert len(by)==7711
    qc=C.Counter();z=[];conflict_examples=[]
    for k,a in sorted(by.items()):
        assert len({tuple(x[i] for i in (0,1,2,3,4,5,6,7,8,9,10)) for x in a})==1
        first=a[0];site,station,stamp,no,qid=k;dt=D.datetime.fromisoformat(stamp);assert 1<=int(no)<=12
        # Original taxa rows, retain only source-declared seagrass taxa; algal rows not host observations.
        v=[x for x in a if x[11] in GRASS]
        if not v:qc['no_seagrass_row']+=1;continue
        if len({x[11] for x in v})!=len(v):qc['duplicate_taxon']+=1;continue
        cov={x[11]:num(x[14]) for x in v}
        if any(x is None or not 0<=x<=100 for x in cov.values()):qc['invalid_cover']+=1;continue
        pos={k:x for k,x in cov.items() if x>0}
        if not pos:qc['no_positive_seagrass_cover']+=1;continue
        dom=[k for k,x in pos.items() if x==max(pos.values())]
        if len(dom)!=1:qc['dominant_tie']+=1;continue
        dom=dom[0]
        # Quadrat-level height and grazing field duplicated across taxa. Conflicts are excluded.
        hs={num(x[15]) for x in a if x[15].strip()}
        gs={x[17] for x in a if x[17].strip()}
        if len(hs)>1 or len(gs)>1:
            qc['conflicting_quadrat_height_or_grazing']+=1;continue
        if any(x is None or x<=0 for x in hs):qc['nonpositive_or_invalid_height']+=1;hs=set()
        if gs and not gs<= {'Yes','No'}:qc['unknown_grazing']+=1;gs=set()
        height=next(iter(hs)) if hs else None;grazing=int(next(iter(gs))=='Yes') if gs else None
        vv=[x for x in v if x[11] in pos]
        # Mixed taxon labels can differ (species-specific recording). Quadrat any-present is defined
        # from all positive-cover seagrass rows; never count each species row independently.
        rs=[x[16] for x in vv]
        assert set(rs)<={'Present','Not present',''}
        if 'Present' in rs and 'Not present' in rs:qc['mixed_positive_taxon_reproduction_labels']+=1
        y=int('Present' in rs) if all(x in ('Present','Not present') for x in rs) else None
        # Distinct missing labels, do not assume negative or copy between taxa.
        strict=all(x[15].strip() and x[17].strip() for x in a)
        if height is None:qc['height_missing']+=1
        if grazing is None:qc['grazing_missing']+=1
        if y is None:qc['reproduction_missing']+=1
        z.append({'site':site,'country':first[1],'location':first[2],'station':station,'stamp':stamp,'date':dt.date().isoformat(),'year':dt.year,'month':dt.month,'qid':qid,'quadrat':int(no),'dominant':dom,'cover':pos[dom],'cover_sum':sum(pos.values()),'richness':len(pos),'height':height,'grazing':grazing,'repro':y,'strict_complete_height_grazing':bool(strict),'single_taxon':len(pos)==1,'repro_mixed': 'Present' in rs and 'Not present' in rs,'repro_all_consistent':len(set(rs))==1,'species_cover':pos})
    return z,dict(qc)
def coverage(a):
    b=[x for x in a if x['grazing'] is not None and x['height'] is not None and x['repro'] is not None]
    return {'quadrats':len(a),'complete':len(b),'sites':len({x['site'] for x in b}),'countries':dict(C.Counter(x['country'] for x in b)),'positive':sum(x['repro'] for x in b),'grazed':sum(x['grazing'] for x in b),'dominant_counts':dict(C.Counter(x['dominant'] for x in b)),'positive_by_site':dict(C.Counter(x['site'] for x in b if x['repro'])),'positive_by_taxon':dict(C.Counter(x['dominant'] for x in b if x['repro']))}
def crude(a):
    z={}
    for g in (0,1):
        v=[r for r in a if r['grazing']==g]
        z[str(g)]={'n':len(v),'height_cm':mean([r['height'] for r in v]),'repro_n':sum(r['repro'] for r in v),'repro_risk':mean([r['repro'] for r in v])}
    return z
def make(a,minarm=2,caliper=None,calendar_day=False):
    kf=lambda r:(r['site'],r['station'],r['date'] if calendar_day else r['stamp'],r['dominant'])
    b=group(a,kf);out=[]
    for k,v in sorted(b.items()):
        c=[x for x in v if x['grazing']==0];t=[x for x in v if x['grazing']==1]
        if min(len(c),len(t))<minarm:continue
        if caliper is not None:
            # Maximum-cardinality one-to-one matching, then minimum total absolute dominant cover gap.
            # Dummy columns allow unmatched controls. Very high costs disallow pairs outside caliper
            # and prioritize valid cardinality (at most 12 quadrats per exact timestamp).
            ca=np.array([[abs(x['cover']-y['cover']) for y in t] for x in c],float)
            n=len(c)+len(t);dummy=(n+1)*(caliper+1)
            cost=np.concatenate([np.where(ca<=caliper,ca,2*dummy),np.full((len(c),len(c)),dummy)],axis=1)
            i,j=linear_sum_assignment(cost)
            pairs=[(c[i0],t[j0]) for i0,j0 in zip(i,j) if j0<len(t) and ca[i0,j0]<=caliper]
            if len(pairs)<minarm:continue
            c,t=map(list,zip(*pairs))
        # Log heights, arithmetic prevalence. Do not log zero or drop all-zero reproduction groups.
        z={}
        for key,vs in [('ungrazed',c),('grazed',t)]:
            z[key]={'n':len(vs),'height':mean([x['height'] for x in vs]),'logheight':mean([math.log(x['height']) for x in vs]),'repro':mean([x['repro'] for x in vs]),'repro_n':sum(x['repro'] for x in vs),'cover':mean([x['cover'] for x in vs]),'cover_sum':mean([x['cover_sum'] for x in vs]),'richness':mean([x['richness'] for x in vs]),'quadrat_ids':[x['qid'] for x in vs]}
        fields=['height','logheight','repro','cover','cover_sum','richness']
        delta={f:z['grazed'][f]-z['ungrazed'][f] for f in fields}
        out.append({'site':k[0],'station':k[1],'stamp':k[2],'dominant':k[3],'country':v[0]['country'],'groups':z,'delta':delta})
    return out
def stat(g,boot=True,seed=20261201):
    if not g:return {'n_groups':0,'sites':0}
    fs=['height','logheight','repro','cover','cover_sum','richness']
    b=group(g,lambda r:r['site'])
    # Equal site weights; average contrasts across available within-site strata.
    A=np.array([[mean([x['delta'][f] for x in v]) for f in fs] for k,v in sorted(b.items())])
    avg=A.mean(0)
    n=len(A);out={'n_groups':len(g),'sites':n,'n_quadrats':sum(x['groups']['grazed']['n']+x['groups']['ungrazed']['n'] for x in g),'positive_quadrats':sum(x['groups']['grazed']['repro_n']+x['groups']['ungrazed']['repro_n'] for x in g),'positive_groups':sum(x['groups']['grazed']['repro_n']+x['groups']['ungrazed']['repro_n']>0 for x in g),'positive_sites':len({x['site'] for x in g if x['groups']['grazed']['repro_n']+x['groups']['ungrazed']['repro_n']>0}),'mean_delta':dict(zip(fs,map(float,avg))),'geometric_height_ratio':math.exp(avg[1]),'site_deltas':{k:dict(zip(fs,map(float,row))) for k,row in zip(sorted(b),A)},'site_equal_arm_means':{k:{f:mean([mean([x['groups'][k][f] for x in v]) for v in b.values()]) for f in ('height','repro','cover')} for k in ('grazed','ungrazed')},'group_signs':{f:{'positive':sum(x['delta'][f]>1e-12 for x in g),'negative':sum(x['delta'][f]<-1e-12 for x in g),'tie':sum(abs(x['delta'][f])<=1e-12 for x in g)} for f in ('height','repro')},'site_signs':{f:{'positive':int((A[:,i]>1e-12).sum()),'negative':int((A[:,i]<-1e-12).sum()),'tie':int((np.abs(A[:,i])<=1e-12).sum())} for i,f in enumerate(fs)}}
    if n>=5 and boot:
        rng=np.random.default_rng(seed);z=A[rng.integers(n,size=(40000,n))].mean(1);ci=np.quantile(z,[.025,.975],axis=0).T
        out['site_bootstrap95_conditional']={k:v.tolist() for k,v in zip(fs,ci)}
        out['height_ratio_ci']=np.exp(ci[1]).tolist()
    if n>=2:
        z=(A.sum(0)-A)/(n-1);out['leave_one_site_ranges']={k:[float(np.min(z[:,i])),float(np.max(z[:,i]))] for i,k in enumerate(fs)}
    return out
def height_full(a):
    # Height outcome does not require reproductive labels; same match design by using zero placeholder
    # solely to reuse the grouping code, never report reproduction in this panel.
    b=[x|{'repro':0} for x in a if x['grazing'] is not None and x['height'] is not None]
    out=stat(make(b,2,10))
    # Remove synthetic reproductive fields, never conflate with observed absence.
    for k in ('positive_quadrats','positive_groups','positive_sites'):out.pop(k,None)
    for k in ('mean_delta','site_bootstrap95_conditional','group_signs','site_signs','leave_one_site_ranges'):
        if k in out:out[k].pop('repro',None)
    for z in out.get('site_deltas',{}).values():z.pop('repro',None)
    for z in out.get('site_equal_arm_means',{}).values():z.pop('repro',None)
    return out
def main():
    a,qc=load(sys.argv[1])
    complete=[x for x in a if x['height'] is not None and x['grazing'] is not None and x['repro'] is not None]
    subsets={'all_dominant':complete,'T_testudinum_dominant':[x for x in complete if x['dominant']==TT],'single_taxon':[x for x in complete if x['single_taxon']],'single_T_testudinum':[x for x in complete if x['single_taxon'] and x['dominant']==TT],'strict_complete':[x for x in complete if x['strict_complete_height_grazing']],'consistent_repro_labels':[x for x in complete if x['repro_all_consistent']]}
    out={};led={}
    for k,v in subsets.items():
        methods={'same_survey':(2,None,False),'cover10':(2,10,False),'cover20':(2,20,False),'same_survey_min1':(1,None,False),'cover10_min1':(1,10,False),'same_calendar_day':(2,None,True)}
        panels={}
        for method,p in methods.items():
            g=make(v,*p);panels[method]=stat(g);led[k+'|'+method]=g
        out[k]={'coverage':coverage(v),'crude':crude(v),'matched':panels}
    # Response-defined reproductive-window descriptive sensitivity. Do not infer population effect.
    g=led['all_dominant|same_survey']
    pos=[x for x in g if x['groups']['grazed']['repro_n']+x['groups']['ungrazed']['repro_n']>0]
    out2=stat(pos)
    res={'source_archive':ARC,'source_sha256':RAW,'qc':qc,'coverage':coverage(a),'panels':out,'height_only_cover10':height_full(a),'positive_group_sensitivity':out2,'quadrat_ledger':a,'matched_ledger':led,'limits':['Taxon records collapsed to one quadrat-visit; flowers/fruits presence defined any positive-cover seagrass taxon Present, all labels explicit. Dominant taxon only defines measured canopy according to protocol; not necessarily reproducing species. Single-positive-taxon sensitivity avoids that ambiguity. No extrapolation to absent host quadrats, no zeros imputed.','Grazing evidence is visual sign, not herbivore identity, dose, duration, or randomized treatment. Canopy measured for dominant species by straightening leaves, not actual flow-deflected canopy, flower height or water flow. Flowers/fruits presence is observed snapshot, not seed production, recruitment, or pollination.','Compare within exact station/timestamp and same dominant taxon; minimum two quadrats each grazing status. Primary same-survey, cover10 matched one-to-one sensitivity chosen before outcome inspection. Cover potentially affected by grazing; conditional comparison not total effect. Sampling positions not permanent marked individuals.','Equal site mean of within-survey contrasts, site-resampled bootstrap conditional on sampled locations, repeated visits and geographically concentrated sites; not randomization inference or population-level sampling CI. Reproductive positives sparse; all-zero surveys kept and reported, positive-group sensitivity response-selected and not confirmatory. No equivalence claim from null intervals.','Any associations can reflect animal habitat choice, season, prior grazing, species composition or detectability; no causal mediation or animal pollination claim.']}
    Path(sys.argv[2]).write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
    compact={k:v for k,v in res.items() if k not in ('quadrat_ledger','matched_ledger')}
    # Retain full diagnostics in artifact; concise log strips repetitive site lists, preserves estimates.
    def slim(x):
        return {k:v for k,v in x.items() if k not in ('site_deltas',)}
    compact['panels']={k:{'coverage':v['coverage'],'crude':v['crude'],'matched':{m:slim(s) for m,s in v['matched'].items()}} for k,v in out.items()}
    print('SGN_RESULT '+json.dumps(compact,allow_nan=False))
if __name__=='__main__':main()
