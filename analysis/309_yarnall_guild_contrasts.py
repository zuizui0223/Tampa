#!/usr/bin/env python3
"""309: within-context guild contrast in the Yarnall edge/fragmentation archive.
Differences between reported LRRs, not pooled abundance or causal traits.
"""
import collections as C,importlib.util,itertools,json,math
from pathlib import Path
import numpy as np
sp=importlib.util.spec_from_file_location('m308',Path(__file__).with_name('308_yarnall_paired_response.py'));m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('yarnall_guild_contrasts');O.mkdir(exist_ok=True)
# Frozen biological contrasts before reading paired guild outcomes.
SPECS=[
 ('small_crustacean_minus_decapod','lowest_taxon',{'small crustacean'},{'decapod'}),
 ('benthic_minus_benthopelagic_fish','guild',{'benthic'},{'benthopelagic'}),
 ('fish_minus_invertebrate','broad_taxon',{'fish'},{'invertebrate'}),
 ('epifauna_minus_infauna','guild',{'epifauna'},{'infauna'})]
def collect(rows,fields,spec):
    name,f,a,b=spec;out=[]
    for k,z in m.group(rows,lambda r:m.key(r,fields)).items():
        if name=='benthic_minus_benthopelagic_fish':
            z=[r for r in z if m.norm(r['broad_taxon'])=='fish']
        if name=='epifauna_minus_infauna':
            z=[r for r in z if m.norm(r['broad_taxon'])=='invertebrate']
        aa=[r for r in z if m.norm(r[f]) in a];bb=[r for r in z if m.norm(r[f]) in b]
        if not aa or not bb:continue
        # Every row is a published LRR, not an individual animal. Within-arm
        # dedup identical taxonomic/measurement estimates, then average LRR.
        def arm(v):
            dd={}
            for r in v:
                key=tuple(m.norm(r[x]) for x in ('target_taxon','broad_taxon','lowest_taxon','guild','collected','data_source'))+m.effect(r)
                dd[key]=r
            q=list(dd.values())
            return float(np.mean([m.effect(r)[0] for r in q])),len(q),sorted({r['target_taxon'] for r in q})
        x,nx,tx=arm(aa);y,ny,ty=arm(bb)
        out.append({'key':dict(zip(fields,k)),'reference':m.norm(aa[0]['reference']),'study_type':m.norm(aa[0]['study_type']),'region':m.norm(aa[0]['global_region']),
                    'first':x,'second':y,'gap':x-y,'n_first':nx,'n_second':ny,'target_first':tx,'target_second':ty})
    return out
def summary(rows):
    if not rows:return {'status':'no_support','contrasts':0,'references':0}
    g=m.group(rows,lambda r:r['reference'])
    # Within publication: equal context weight, then publications equal weight.
    A=np.array([[np.mean([r[k] for r in z]) for k in ('first','second','gap')]+
                [np.mean([r['first']*r['second']<0 for r in z])] for _,z in sorted(g.items())])
    a=A.mean(0);names=['first_lrr','second_lrr','difference_lrr','opposite_sign_fraction']
    out={'status':'estimated' if len(A)>=5 else 'small_support','contrasts':len(rows),'references':len(A),
      'regions':sorted({r['region'] for r in rows}),'means':dict(zip(names,a.tolist())),
      'positive_reference_gaps':int((A[:,2]>0).sum()),'negative_reference_gaps':int((A[:,2]<0).sum()),
      'per_reference':{k:{'contrasts':len(g[k]),**dict(zip(names,v.tolist()))} for k,v in zip(sorted(g),A)}}
    if len(A)>=5:
        rng=np.random.default_rng(309);B=A[rng.integers(len(A),size=(9999,len(A)))].mean(1)
        out['bootstrap95']=dict(zip(names,np.quantile(B,[.025,.975],axis=0).T.tolist()))
        n=len(A)
        S=np.array(list(itertools.product((-1.,1.),repeat=n))) if n<=15 else rng.choice([-1.,1.],size=(19999,n))
        z=(S*A[:,2]).mean(1)
        out['conditional_sign_p']=float((1+np.count_nonzero(abs(z)>=abs(a[2])-1e-12))/(len(z)+1))
        out['leave_reference_out_gap']={k:float(np.delete(A,i,0)[:,2].mean()) for i,k in enumerate(sorted(g))}
    return out
def bh(results):
    q=sorted([(k,v['conditional_sign_p']) for k,v in results.items() if 'conditional_sign_p' in v],key=lambda r:r[1]);z=1.
    for i in range(len(q)-1,-1,-1):
        k,p=q[i];z=min(z,p*len(q)/(i+1));results[k]['BH_exploratory_family']=float(z)
    return len(q)
def main():
    raw,src=m.load();assert src['sha256']=='e5b4133b50fa94f122eb2aee4421a7d39f7e1ca46e0c64453640ccd3c7189d67'
    d=[r for r in raw if m.kind(r)=='density' and m.effect(r) is not None and m.norm(r['reference'])]
    out={};ledger={}
    for lab,rows,fields in [('natural', [r for r in d if m.norm(r['sg_type'])=='natural'],m.FIELDS),
      ('natural_same_gear',[r for r in d if m.norm(r['sg_type'])=='natural' and m.norm(r['collected'])],m.FIELDS+['collected']),
      ('natural_same_gear_source',[r for r in d if m.norm(r['sg_type'])=='natural' and m.norm(r['collected']) and m.norm(r['data_source'])],m.FIELDS+['collected','data_source']),
      ('artificial',[r for r in d if m.norm(r['sg_type'])=='artificial'],m.FIELDS),
      ('all_materials',d,m.FIELDS)]:
        out[lab]={};ledger[lab]={}
        for t in ('all','edge effect','fragmentation'):
            a=[r for r in rows if t=='all' or m.norm(r['study_type'])==t];v={}
            for s in SPECS:
                z=collect(a,fields,s);v[s[0]]=summary(z);ledger[lab][t+'|'+s[0]]=z
            n=bh(v);out[lab][t]={'tests':v,'BH_family_n':n,'source_density_rows':len(a)}
    j={'source':src,'panels':out,'limits':['Reanalysis of Yarnall et al. published effect sizes, not an independent literature review. Exact published comparison metadata including seagrass species/type, study type, location, dates, definitions and covariate levels. Same metadata does not prove shared physical sample, area or gear. Same gear and same source table sensitivity. Natural primary; artificial and mixed material separated.','Within a context average LRRs of distinct reported taxa in each arm then difference. Average context differences within publication, then equal publication weights. This is a comparison of typical reported taxon responses, NOT total fish vs invertebrate abundance or directly measured co-occurrence. Source broad/lowest taxon and guild labels used, no inferred behavioral traits.','Reference bootstrap conditional on the literature, no known paired sampling covariance, study-level sign flip symmetry approximate; BH within each four-contrast panel only, repeated panels overlap. Small support retained without formal p or CI. No causal guild effect or temporal population change. Original paper already contrasted pooled guild responses; within-context estimand only. No main/TNC/manuscript changes.']}
    (O/'results.json').write_text(json.dumps(j|{'ledger':ledger},indent=2,allow_nan=False)+'\n')
    print('YARNALL_GUILD_JSON '+json.dumps(j,allow_nan=False),flush=True)
if __name__=='__main__':main()
