#!/usr/bin/env python3
"""308: matched plant and animal response ratios, Yarnall et al. archive.
Primary exact published contrast metadata; equal-reference descriptive aggregation.
Not independent replication of the original meta-analysis.
"""
import collections as C,csv,hashlib,io,itertools,json,math,re,urllib.request as U
from pathlib import Path
import numpy as np
O=Path('yarnall_paired_response');O.mkdir(exist_ok=True)
URL='https://datadocs.bco-dmo.org/dataset/864783/file/3YY3gJnip0BYL5/comparing_edge_frag_LRR.csv'
MD5='65b4d1f9c32cdd7bb0c450f61ce47f27'
FIELDS=['study_type','reference','month_start','year_start','month_end','year_end','latitude','longitude','location','global_region','sg_type','sg_spp','frag_def','cont_def','edge_def','int_def','covariate','covariate_level']
def norm(v):
    s=' '.join(str(v or '').strip().split())
    return '' if s.lower() in ('na','nd','nan','n/a','null','none') else s.casefold()
def num(v):
    try:
        z=float(v)
        return z if math.isfinite(z) else None
    except (TypeError,ValueError):return None
def load():
    with U.urlopen(U.Request(URL,headers={'User-Agent':'Seagrass reproducibility research','Accept-Encoding':'identity'}),timeout=60) as f:b=f.read(2_000_001)
    assert len(b)<2_000_001
    md5=hashlib.md5(b).hexdigest();sha=hashlib.sha256(b).hexdigest()
    assert md5==MD5,('provider MD5 differs',md5,sha)
    raw=b.decode('utf-8-sig')
    # Provider may include a conventional header above CSV field names.
    lines=raw.splitlines(keepends=True)
    hidx=next(i for i,s in enumerate(lines) if 'study_type' in s and 'reference' in s and 'biotic_response' in s)
    r=csv.DictReader(io.StringIO(''.join(lines[hidx:])))
    rows=list(r);assert len(rows)>100 and all(None not in x for x in rows)
    assert set(FIELDS+['biotic_response','LRRi','Vi','RR','target_taxon','broad_taxon','lowest_taxon','guild','data_source','collected'])<=set(r.fieldnames),r.fieldnames
    (O/'original.csv').write_bytes(b)
    return rows,{'url':URL,'md5':md5,'sha256':sha,'bytes':len(b),'header':r.fieldnames,'header_prefix_lines':hidx,'rows':len(rows)}
def group(rows,key):
    g=C.defaultdict(list)
    for r in rows:g[key(r)].append(r)
    return g
def kind(r):
    v=norm(r['biotic_response'])
    if 'shoot' in v and 'density' in v:return 'shoot'
    if v=='density' or ('density' in v and 'shoot' not in v):return 'density'
    if 'survival' in v:return 'survival'
    return 'other'
def effect(r):
    a=num(r['LRRi']);v=num(r['Vi']);rr=num(r['RR'])
    if a is None or v is None or v<0 or rr is None or rr<=0:return None
    # LRR is provider's own effect; tolerate display rounding, reject obvious disagreement.
    if abs(math.log(rr)-a)>.02:return None
    return a,v
def key(r,fields):return tuple(norm(r[k]) for k in fields)
def taxon(r):
    # Source schema prose may transpose broad/lowest labels; identify exact broad
    # names only, retaining explicit raw field and avoiding guild inference.
    vals={norm(r[k]) for k in ('broad_taxon','lowest_taxon','target_taxon')}
    z=vals & {'fish','invertebrate','invertebrates','nekton'}
    if 'invertebrates' in z:z.remove('invertebrates');z.add('invertebrate')
    if len(z)==1:return next(iter(z))
    return 'other_or_ambiguous'
def pair(rows,fields,relaxed=False):
    by=group(rows,lambda r:key(r,fields));out=[];qc=C.Counter();unmatched=[]
    for k,rs in by.items():
        ps=[r for r in rs if kind(r)=='shoot'];fs=[r for r in rs if kind(r) in ('density','survival')]
        if not ps:
            if fs:qc['fauna_only_keys']+=1
            continue
        if not fs:qc['plant_only_keys']+=1;unmatched.append({'key':dict(zip(fields,k)),'plant_rows':len(ps)});continue
        # Identical reported plant estimates can be repeated for different fauna.
        uv=set(effect(r) for r in ps)
        if len(uv)!=1 or None in uv:
            qc['ambiguous_plant_keys']+=1;continue
        a,v=next(iter(uv))
        # At broad sensitivity never discard incompatible explicit covariates:
        # all plant/fauna entries sharing relaxed key must agree on nonblank
        # original covariate levels AND names. Missing is not a wildcard.
        ref=norm(ps[0]['reference'])
        for r in fs:
            if relaxed and any(norm(r[f])!=norm(ps[0][f]) for f in ['covariate','covariate_level','sg_type','sg_spp']):
                qc['relaxed_covariate_disagreement']+=1;continue
            y=effect(r)
            if y is None:qc['invalid_fauna_effect']+=1;continue
            f,w=y
            out.append({'key':dict(zip(fields,k)),'reference':ref,'study_type':norm(r['study_type']),'region':norm(r['global_region']),
                'response':kind(r),'group':taxon(r),'guild':norm(r['guild']),'target':r['target_taxon'],'broad':r['broad_taxon'],'lowest':r['lowest_taxon'],
                'plant':a,'plant_vi':v,'fauna':f,'fauna_vi':w,'gap':f-a,'source':r['data_source'],'gear':r['collected'],
                'plant_sources':sorted({p['data_source'] for p in ps}),'strict':not relaxed})
        qc['matched_keys']+=1
    return out,dict(qc),unmatched
def summarize(rows,seed=308):
    # Average lower-level reported animal effect estimates within a contrast,
    # then contrasts within publication. No taxon-count weighting of studies.
    # Rates for sign quadrants are likewise averaged across rows then keys.
    if not rows:return {'status':'no_support','rows':0}
    g=group(rows,lambda r:r['reference']);ref=[];detail={}
    fields=['plant_lrr','fauna_lrr','gap','plant_down','fauna_up','plant_down_fauna_up','plant_up_fauna_down','plant_down_fauna_nonnegative','strong_opposite']
    for s,z in sorted(g.items()):
        by=group(z,lambda r:tuple(r['key'].values()));out=[]
        for k,v in by.items():
            p=np.array([r['plant'] for r in v]);f=np.array([r['fauna'] for r in v])
            # Marginal normal approximation, Bonferroni 2.24 threshold each
            # for both endpoint signs; descriptive count not formal joint test.
            strong=np.array([(r['plant']+2.2414*math.sqrt(r['plant_vi'])<0 and r['fauna']-2.2414*math.sqrt(r['fauna_vi'])>0) or (r['plant']-2.2414*math.sqrt(r['plant_vi'])>0 and r['fauna']+2.2414*math.sqrt(r['fauna_vi'])<0) for r in v])
            out.append([p.mean(),f.mean(),(f-p).mean(),(p<0).mean(),(f>0).mean(),((p<0)&(f>0)).mean(),((p>0)&(f<0)).mean(),((p<0)&(f>=0)).mean(),strong.mean()])
        a=np.mean(out,axis=0);ref.append(a);detail[s]={'rows':len(z),'contrasts':len(by),'region':sorted({r['region'] for r in z}),**dict(zip(fields,a.tolist()))}
    A=np.array(ref);mu=A.mean(0)
    out={'status':'estimated' if len(A)>=5 else 'descriptive_small_support','rows':len(rows),'references':len(A),'contrasts':sum(v['contrasts'] for v in detail.values()),
         'regions':dict(C.Counter(r['region'] for r in rows)),
         'equal_reference':dict(zip(fields,mu.tolist())),'by_reference':detail,
         'opposite_fraction_given_plant_down':float(mu[5]/mu[3]) if mu[3]>0 else None,
         'gap_geometric_ratio':float(math.exp(mu[2])) if abs(mu[2])<50 else None,
         'reference_positive_gap':int((A[:,2]>0).sum())}
    if len(A)>=5:
        rng=np.random.default_rng(seed);B=A[rng.integers(len(A),size=(9999,len(A)))].mean(1)
        out['reference_bootstrap95']=dict(zip(fields,np.quantile(B,[.025,.975],axis=0).T.tolist()))
        use=B[:,3]>0
        out['conditional_opposite_fraction_bootstrap95']=np.quantile(B[use,5]/B[use,3],[.025,.975]).tolist() if use.any() else None
        out['leave_reference_out_gap']={s:float(np.delete(A,i,0)[:,2].mean()) for i,s in enumerate(detail)}
        # Study-average LRR covariance; not a mechanism or regression calibration.
        if np.std(A[:,0])>1e-12 and np.std(A[:,1])>1e-12:out['reference_mean_lrr_correlation']=float(np.corrcoef(A[:,0],A[:,1])[0,1])
    return out
def panels(ledger):
    o={}
    for t in ['all',*sorted({r['study_type'] for r in ledger})]:
        a=[r for r in ledger if t=='all' or r['study_type']==t]
        d=[r for r in a if r['response']=='density']
        o[t]={'all_density':summarize(d),'survival':summarize([r for r in a if r['response']=='survival'])}
        for g in sorted({r['group'] for r in d}):o[t][g]=summarize([r for r in d if r['group']==g])
        for g in sorted({r['guild'] for r in d}):
            if g:o[t]['guild:'+g]=summarize([r for r in d if r['guild']==g])
    return o
def main():
    rows,src=load();valid=[];qc=C.Counter()
    for r in rows:
        qc['response:'+kind(r)]+=1
        if effect(r) is None:qc['invalid_lrr_rr_or_variance']+=1;continue
        if not norm(r['reference']) or not norm(r['study_type']):qc['missing_reference_type']+=1;continue
        if norm(r['sg_type'])!='natural':qc['not_explicit_natural']+=1;continue
        valid.append(r)
    audit={'source':src,'qc':dict(qc),'valid_rows':len(valid),'references':len({norm(r['reference']) for r in rows}),
           'levels':{k:dict(C.Counter(norm(r[k]) for r in rows)) for k in ('study_type','sg_type','biotic_response','broad_taxon','lowest_taxon','guild','global_region')},
           'first_plant_rows':[r for r in valid if kind(r)=='shoot'][:3]}
    # Secondary key drops coordinates and time (which are often missing in
    # one endpoint), but still requires unique plant estimate and exact all
    # other habitat/stratum metadata. This is not an exact co-measurement.
    strict,q,u=pair(valid,FIELDS)
    relax_fields=[f for f in FIELDS if f not in ('latitude','longitude','month_start','year_start','month_end','year_end')]
    relaxed,rq,ru=pair(valid,relax_fields,True)
    out={'audit':audit,'strict_support':q,'relaxed_support':rq,'strict':panels(strict),'relaxed':panels(relaxed),
         'strict_unmatched_plant_keys':u,'limits':['Yarnall et al. 2022 Ecology e3603, DOI 10.1002/ecy.3603; public archive DOI 10.26008/1912/bco-dmo.864783.1 CC BY4.0. Original paper already compares average edge/fragmentation and habitat-fauna relationships. Additional same-metadata pairing only, no new literature search or independent meta-analysis.','Edge vs interior and fragmented vs continuous are spatial contrasts, not temporal declines or recovery. Exact source reference/location/approximate dates/coordinates/species/habitat definition/covariate match does not prove identical plot, observation period or area. Natural seagrass only. Ambiguous plant estimates excluded; repeated identical plant values collapsed. Relaxed key removes date/coordinate fields and is explicitly weaker; not exact co-measurement.','Average reported faunal LRRs within matched metadata key then within reference; average log response not total abundance across taxa. No inference to per-shoot density without source area/denominator audit. Gap = difference of reported log response ratios only; for survival do not interpret as per-shoot load. Signs include sampling error; 2.2414 marginal SE screen descriptive under approximate normality, not equivalence or corrected significance.','Bootstrap references conditional on sampled literature; repeated strata and taxa dependent, shared study authors and sites unresolved. No inverse-variance weighting since paired covariance unknown. Cannot infer causal habitat use, ecosystem function, or global population trends. No main/TNC/manuscript changes.']}
    (O/'results.json').write_text(json.dumps(out|{'strict_ledger':strict,'relaxed_ledger':relaxed},indent=2,allow_nan=False)+'\n')
    # Full auditable summaries without repeated study-level rows in each guild.
    compact={k:{t:{g:{a:b for a,b in z.items() if a!='by_reference'} for g,z in ps.items()} for t,ps in out[k].items()} for k in ('strict','relaxed')}
    print('YARNALL_PAIRED_JSON '+json.dumps(out|compact,allow_nan=False),flush=True)
if __name__=='__main__':main()
