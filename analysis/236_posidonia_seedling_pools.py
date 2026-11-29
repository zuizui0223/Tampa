#!/usr/bin/env python3
"""Adult-only microsatellite pool references vs actual seedling genotypes, not parentage."""
import collections as C,csv,hashlib,io,json,math,re,sys,zipfile
from pathlib import Path
import numpy as np
ARCH='d6954e05b2657eae359f047d8f9c4901ae320ccbcd28fd4595b50f4de241df56'
CSV='3081acdbd8b7bc330851ebf2057a4d4a7f279d8c3484e2c38f7c78494d6aca9d'
README='28c3e8ea6f3f3e365b3c7bd564a6112f5d7b13f6169f1a58e9898c3c33e488a7'
LOCI=['PaA1','PaA105','PaA120','PaB6','PaB8','PaB112','PaD113']
MODELS=['local_distinct','local_external','external_distinct','regional_distinct','local_self_reference']
def sha(b):return hashlib.sha256(b).hexdigest()
def load(path):
    b=Path(path).read_bytes();assert sha(b)==ARCH
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        raw=z.read(next(k for k in z.namelist() if k.endswith('PaustralisRIpopgeneticsRawdata.csv')))
        rd=z.read(next(k for k in z.namelist() if k.endswith('README.md')))
    assert sha(raw)==CSV and sha(rd)==README
    try:txt=rd.decode('utf-8-sig');enc='utf-8-sig'
    except UnicodeDecodeError:txt=rd.decode('mac_roman');enc='mac_roman'
    print('SOURCE_README '+json.dumps({'encoding':enc,'text':txt}))
    rr=list(csv.reader(io.StringIO(raw.decode('utf-8-sig'))));assert len(rr)==387
    h=rr[2];assert h[:7]==['Pop #','Sample site','Latitude (S)','Longitude (E)','Sample code','Year collected','Life stage']
    assert h[7:21]==['Locus '+k+'-'+i for k in LOCI for i in ('a','b')]
    qc=C.Counter();allgroups=C.Counter();validgroups=C.Counter();bad=C.Counter();groups=C.defaultdict(list);seen=set()
    for x in rr[3:]:
        if not any(s.strip() for s in x):qc['blank_rows']+=1;continue
        if not re.fullmatch(r'\d+',x[0].strip()):qc['non_sample_rows']+=1;continue
        pop,site,lat,lon,id,year,stage=(s.strip() for s in x[:7])
        key=(pop,site,year,stage,id)
        assert key not in seen,('duplicate',key)
        seen.add(key);allgroups[(site,year,stage)]+=1
        if not all(key):qc['missing_key']+=1;continue
        if any(s.strip() for s in x[21:]):
            qc['additional_columns_nonempty']+=1
            bad['additional:'+str([s for s in x[21:] if s.strip()])[:100]]+=1;continue
        # Strict integer-pair subset; do not interpret triploid/complex calls as diploid.
        a=[s.strip() for s in x[7:21]]
        if not all(re.fullmatch(r'[1-9]\d*',s) and int(s)>0 for s in a):
            qc['incomplete_or_non_integer_pair']+=1
            for s in a:
                if not (re.fullmatch(r'[1-9]\d*',s) and int(s)>0):bad[s]+=1
            continue
        if stage.lower() not in ('adult','seedling'):qc['unrecognized_stage']+=1;continue
        g=tuple(np.sort(np.array(list(map(int,a))).reshape(7,2),axis=1).ravel().tolist())
        groups[(site,year,stage.lower())].append((id,g));validgroups[(site,year,stage)]+=1
    audit={'provider_rows_including_header':len(rr),'all_samples':sum(allgroups.values()),'valid_samples':sum(map(len,groups.values())),'qc':dict(qc),'nonstandard_tokens':dict(bad),'all_groups':{str(k):v for k,v in allgroups.items()},'valid_groups':{str(k):v for k,v in validgroups.items()}}
    print('POS_QC '+json.dumps(audit))
    assert len({k[0] for k in groups if k[2]=='adult'})==4
    return groups,audit
def genotypes(rows):
    return np.array(sorted(set(g for _,g in rows))).reshape(-1,7,2)
def matrices(local,other,locus,alpha):
    # Arrays hold unique exact MLGs within each sampled site; possible cross-site identical MLGs are not resolved.
    a=local[:,locus,:];b=other[:,locus,:];v=sorted(set(a.ravel())|set(b.ravel()));ix={x:i for i,x in enumerate(v)}
    K=len(v)+1;A=np.zeros((len(a),K));B=np.zeros((len(b),K))
    for i,x in enumerate(a):
        for y in x:A[i,ix[y]]+=.5
    for i,x in enumerate(b):
        for y in x:B[i,ix[y]]+=.5
    R=np.concatenate([A,B])
    def distinct(M):
        n=len(M);assert n>=2
        s=M.sum(axis=0);return np.maximum((np.outer(s,s)-M.T@M)/(n*(n-1)),0)
    pool=R.mean(axis=0);prior=(1-.01)*pool+.01/K
    # Smooth every model towards the same regional adult-derived independent pair reference.
    # Extra OTHER bin is fixed without using any seedling data.
    P=np.array([distinct(A),(np.outer(A.mean(axis=0),B.mean(axis=0))+np.outer(B.mean(axis=0),A.mean(axis=0)))/2,distinct(B),distinct(R),A.T@A/len(A)])
    P=(1-alpha)*P+alpha*np.outer(prior,prior)[None,:,:]
    assert np.allclose(P.sum(axis=(1,2)),1)
    return P,ix
def score(g,mats):
    gt=np.array(g).reshape(7,2);loss=[];h=[];novel=0
    for j,(P,ix) in enumerate(mats):
        a,b=(ix.get(x,len(ix)) for x in gt[j]);novel+=int(a==len(ix))+int(b==len(ix))
        p=P[:,a,b]*(1 if a==b else 2)
        assert np.all(p>0);loss.append(-np.log(p))
        h.append(1-np.trace(P,axis1=1,axis2=2))
    return {'loss':np.mean(loss,axis=0).tolist(),'locus_loss':np.array(loss).tolist(),'expected_H':np.mean(h,axis=0).tolist(),'observed_H':float(np.mean(gt[:,0]!=gt[:,1])),'alleles_not_in_sampled_regional_adults':novel}
def summary(rows):
    l=np.array([r['loss'] for r in rows]);h=np.array([r['expected_H'] for r in rows]);ll=np.array([r['locus_loss'] for r in rows])
    return {'n':len(rows),'loss':l.mean(axis=0).tolist(),'delta_vs_local':(l.mean(axis=0)-l.mean(axis=0)[0]).tolist(),'observed_H':float(np.mean([r['observed_H'] for r in rows])),'expected_H':h.mean(axis=0).tolist(),'locus_delta_vs_local':(ll.mean(axis=0)-ll.mean(axis=0)[:,0:1]).tolist(),'novel_regional_alleles':sum(r['alleles_not_in_sampled_regional_adults'] for r in rows)}
def analyze(groups,alpha):
    adult=C.defaultdict(list)
    for (site,yr,stage),r in groups.items():
        if stage=='adult':adult[site].extend(r)
    A={k:genotypes(v) for k,v in adult.items()}
    audit={k:{'ramets':len(adult[k]),'exact_genets':len(a),'adult_years':sorted({y for s,y,t in groups if s==k and t=='adult'})} for k,a in A.items()}
    out={};ledger=[]
    for (s,y,t),rows in sorted(groups.items()):
        if t!='seedling':continue
        if s not in A:raise ValueError('seedling unmatched '+s)
        external=np.concatenate([a for k,a in A.items() if k!=s])
        mats=[matrices(A[s],external,j,alpha) for j in range(7)]
        rr=[]
        for id,g in rows:
            z=score(g,mats);z.update(id=id,site=s,year=y);rr.append(z)
        out[s+'|'+y]=summary(rr);ledger.extend(rr)
    # adult holdout excludes entire exact MLG from local training, no seedling fitting.
    ad={}
    for s,a in A.items():
        external=np.concatenate([v for k,v in A.items() if k!=s]);rows=[]
        for i,g in enumerate(a):
            local=np.delete(a,i,axis=0)
            if len(local)<2:continue
            rows.append(score(g.ravel(),[matrices(local,external,j,alpha) for j in range(7)]))
        if rows:ad[s]=summary(rows)
    aa=np.array([x['delta_vs_local'] for x in out.values()])
    return {'adults':audit,'seedling_cohorts':out,'equal_cohort_delta_vs_local':aa.mean(axis=0).tolist(),'adult_holdout':ad,'ledger':ledger}
def main():
    groups,audit=load(sys.argv[1])
    result={'source_sha':CSV,'audit':audit,'models':MODELS,'loci':LOCI,'panels':{},'limits':['Source includes possible triploid calls; strict numeric diploid-pair subset, excludes nonstandard and additional fields. Confirm source README coding; numerical two-allele calls may not rule out actual triploidy.','Adults and seedlings from different years. Adult meadows sampled rather than all possible parents; sampled seedlings have already experienced dispersal and establishment/survival. No origin/paternity or pollen versus seed transport inference.','Unique exact adult MLG within site, not validated genets; possible shared MLG across sites. External pool includes other sampled sites only. Fixed empirical Mendelian pair distributions with shared prior smoothing; per-locus marginal scores, no p-values. Cohorts not independent replicated studies.','Comparison is an independent species/stage/data source; prior paper already characterized diversity and assigned recruits, not discovery of dispersal or mating.']}
    for a in [.02,.1]:result['panels'][str(a)]=analyze(groups,a)
    Path(sys.argv[2]).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    compact={**result,'panels':{k:{j:x for j,x in v.items() if j!='ledger'} for k,v in result['panels'].items()}}
    print('POS_ANALYSIS '+json.dumps(compact,allow_nan=False))
if __name__=='__main__':main()
