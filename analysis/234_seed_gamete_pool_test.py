#!/usr/bin/env python3
"""Genetic composition of observed seeds vs adult-only candidate gamete pools.
Not a parentage assignment, pollen dispersal model or origin estimate.
"""
import collections as C,gzip,hashlib,json,math,re,sys,urllib.request as U
from pathlib import Path
import numpy as np
REF='bec412e35b8669b2850bf8f1d525e5c0ab850d00'
SRC={'data/SNPs/zos_7chr.214adults.99seeds.90perc.vcf.gz':'1078e972b73a7a7ecb42c45fc66a790d4b4b376f','data/214adults99seeds_noClones_clean':'080e05545930f83b2d298798b77f77596830d681'}
OUT=Path('gamete_pools');OUT.mkdir(exist_ok=True)
MODELS=['local_depth','same_meadow','local_plus_other_depth','local_plus_other_meadow','region','local_self_reference']
def get(path,sha):
    u='https://raw.githubusercontent.com/esotka/ZosteraSNPs/'+REF+'/'+path
    with U.urlopen(U.Request(u,headers={'User-Agent':'Tampa-reproductive-genetics/1.0','Accept-Encoding':'identity'}),timeout=80) as f:b=f.read(20_000_001)
    assert len(b)<20_000_001
    assert hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()==sha,(path,'blob')
    (OUT/Path(path).name).write_bytes(b)
    return b
def read():
    raw={p:get(p,h) for p,h in SRC.items()}
    ids=raw['data/214adults99seeds_noClones_clean'].decode().split()
    assert len(ids)==313 and len(set(ids))==313 and all(re.fullmatch(r'[DLNW][DS][123]_\d{2}[AS]',x) for x in ids)
    audit=C.Counter();chrom=[];pos=[];geno=[];header=None
    for ln in gzip.decompress(raw[next(p for p in raw if p.endswith('.gz'))]).decode().splitlines():
        if ln.startswith('##'):continue
        x=ln.split('\t')
        if ln.startswith('#CHROM'):
            header=x[9:];assert len(set(header))==len(header);assert set(ids)<=set(header),(len(header),len(set(ids)-set(header)))
            ix=[header.index(s)+9 for s in ids];continue
        assert header is not None and len(x)==len(header)+9
        audit['source_variants']+=1
        if len(x[3])!=1 or len(x[4])!=1 or x[3] not in 'ACGT' or x[4] not in 'ACGT':audit['nonbiallelic_snp']+=1;continue
        fmt=x[8].split(':');assert 'GT' in fmt;k=fmt.index('GT')
        aa=[]
        for i in ix:
            gt=x[i].split(':')[k]
            if gt in ('0/0','0|0'):aa.append(0.)
            elif gt in ('0/1','1/0','0|1','1|0'):aa.append(.5)
            elif gt in ('1/1','1|1'):aa.append(1.)
            elif '.' in gt:aa.append(np.nan)
            else:raise ValueError('Unexpected GT '+gt)
        chrom.append(x[0]);pos.append(int(x[1]));geno.append(aa)
    X=np.array(geno).T
    assert X.shape[0]==313 and X.shape[1]>1000
    adult=np.array([s.endswith('A') for s in ids]);assert adult.sum()==214
    return ids,X,np.array(chrom),np.array(pos),adult,dict(audit)
def freq(x):
    ok=np.isfinite(x);n=ok.sum(axis=0);s=np.nansum(x,axis=0);q=np.nansum(x*x,axis=0)
    p=np.divide(s,n,out=np.zeros_like(s),where=n>0)
    return n,p,s,q
def different(x):
    n,p,s,q=freq(x)
    p11=np.divide(s*s-q,n*(n-1),out=np.zeros_like(s),where=n>=2)
    p00=1-2*p+p11
    p01=2*(p-p11)
    out=np.clip(np.stack([p00,p01,p11]),0,1)
    out[:,n<2]=np.nan
    return out,n
def between(a,b):
    n,p,_,_=freq(a);m,q,_,_=freq(b)
    out=np.stack([(1-p)*(1-q),p*(1-q)+(1-p)*q,p*q]);out[:,(n<2)|(m<2)]=np.nan
    return out,np.minimum(n,m)
def self_ref(a):
    n,p,s,q=freq(a)
    out=np.stack([np.divide(n-2*s+q,n,out=np.zeros_like(s),where=n>0),np.divide(2*(s-q),n,out=np.zeros_like(s),where=n>0),np.divide(q,n,out=np.zeros_like(s),where=n>0)])
    out[:,n<2]=np.nan
    return out,n
def predictions(X,ids,adult,train,site,depth):
    a=np.array([i[:1]==site and i[1]==depth for i in ids])
    b=np.array([i[:1]==site for i in ids])
    local=X[train&a];same=X[train&b];otherdepth=X[train&b&~a];external=X[train&~b];reg=X[train]
    if min(map(len,(local,same,otherdepth,external)))<3:raise ValueError('small donor panel')
    sources=[different(local),different(same),between(local,otherdepth),between(local,external),different(reg),self_ref(local)]
    mat=np.array([x[0] for x in sources]);nn=np.array([x[1] for x in sources])
    ok=(nn.min(axis=0)>=3)&np.isfinite(mat).all(axis=(0,1))
    assert np.allclose(mat[:,:,ok].sum(axis=1),1)
    return mat,ok,{'local_depth':len(local),'same_meadow':len(same),'other_depth':len(otherdepth),'other_meadow':len(external),'region':len(reg)}
def score(X,ids,chrom,pos,adult,eps,mode,thin):
    # fixed adult-only pools; hold entire adult collection grid out for reference.
    # no seed outcome estimates or tuning. All models compared on identical called loci.
    rows=[]
    split=C.defaultdict(list)
    for i,s in enumerate(ids):
        if mode=='seed' and not adult[i]:split[s[:2]].append(i)
        if mode=='adult_grid_holdout' and adult[i]:split[s[:3]].append(i)
    for key,ix in sorted(split.items()):
        train=adult.copy()
        if mode=='adult_grid_holdout':train&=np.array([s[:3]!=key for s in ids])
        mat,ok,n=predictions(X,ids,adult,train,key[0],key[1])
        _,p,_,_=freq(X[train]);ok&=(p>=.05)&(p<=.95)
        if thin:
            keep=np.zeros(len(chrom),bool);seen=set()
            for j in np.flatnonzero(ok):
                k=(chrom[j],pos[j]//thin)
                if k not in seen:seen.add(k);keep[j]=True
            ok&=keep
        mat=(1-eps)*mat+eps/3
        for i in ix:
            z=ok&np.isfinite(X[i]);called=int(z.sum())
            if called<50:continue
            gt=(X[i,z]*2).astype(int);probs=mat[:,:,z]
            assert np.all(probs>0)
            sc=-np.log(probs[:,gt,np.arange(called)])
            he=probs[:,1,:]
            cr=[]
            for c in sorted(set(chrom[z])):
                q=chrom[z]==c
                if q.sum()>0:cr.append({'chrom':c,'n':int(q.sum()),'loss':sc[:,q].mean(axis=1).tolist(),'observed_H':float(np.mean(gt[q]==1)),'expected_H':he[:,q].mean(axis=1).tolist()})
            rows.append({'id':ids[i],'grid':ids[i][:3],'group':ids[i][:2],'meadow':ids[i][0],'called':called,'donors':n,'loss':sc.mean(axis=1).tolist(),'observed_H':float(np.mean(gt==1)),'expected_H':he.mean(axis=1).tolist(),'chrom':cr})
    return rows
def group_mean(rows):
    l=np.array([r['loss'] for r in rows]);h=np.array([r['expected_H'] for r in rows]);obs=np.array([r['observed_H'] for r in rows])
    by=C.defaultdict(list)
    for i,r in enumerate(rows):by[r['grid']].append(i)
    # Equal collection-grid means, rather than treating 99 seeds as independent.
    gm=np.array([l[ix].mean(axis=0) for ix in by.values()])
    gh=np.array([h[ix].mean(axis=0) for ix in by.values()])
    go=np.array([obs[ix].mean() for ix in by.values()])
    return {'n':len(rows),'grids':len(by),'called_min':min(r['called'] for r in rows),'called_median':float(np.median([r['called'] for r in rows])),'mean_loss_equal_grid':gm.mean(axis=0).tolist(),'loss_delta_vs_local':(gm.mean(axis=0)-gm.mean(axis=0)[0]).tolist(),'observed_H_equal_grid':float(go.mean()),'expected_H_equal_grid':gh.mean(axis=0).tolist(),'H_delta_vs_local':(gh.mean(axis=0)-gh.mean(axis=0)[0]).tolist(),'grid_model_wins_vs_local':(gm<gm[:,0,None]).sum(axis=0).tolist()}
def summarize(rows):
    g=C.defaultdict(list)
    for r in rows:g[r['meadow']].append(r)
    meadows={k:group_mean(v) for k,v in sorted(g.items())}
    allm=np.array([x['mean_loss_equal_grid'] for x in meadows.values()])
    chrom={}
    for ch in sorted({c['chrom'] for r in rows for c in r['chrom']}):
        rr=[{**r,**c,'called':c['n']} for r in rows for c in r['chrom'] if c['chrom']==ch]
        gs=C.defaultdict(list)
        for r in rr:gs[r['meadow']].append(r)
        lm=np.array([group_mean(v)['mean_loss_equal_grid'] for v in gs.values()])
        chrom[ch]={'meadows':len(gs),'n':len(rr),'delta_vs_local_equal_meadow':(lm.mean(axis=0)-lm.mean(axis=0)[0]).tolist()}
    return {'n':len(rows),'meadows':meadows,'equal_meadow_mean_loss':allm.mean(axis=0).tolist(),'equal_meadow_delta_vs_local':(allm.mean(axis=0)-allm.mean(axis=0)[0]).tolist(),'chromosomes':chrom,'rows':rows}
def selftest():
    a=np.array([[0.,.5],[1.,.5]])
    x,n=different(a)
    assert np.allclose(x,[[0,.25],[1,.5],[0,.25]])
    y,n=between(a[:1].repeat(2,axis=0),a[1:].repeat(2,axis=0))
    assert np.allclose(x,y)
def main():
    selftest();ids,X,ch,pos,adult,audit=read()
    result={'source_ref':REF,'source_blobs':SRC,'n_adult':int(adult.sum()),'n_seed':int((~adult).sum()),'variants':X.shape[1],'chromosomes':dict(C.Counter(ch)),'audit':audit,'models':MODELS,'panels':{},'limits':['Seeds collected in sediment, not mapped maternal shoots, offspring survival unknown. Adult candidate pools are sampled clone-filtered genets, not known parents. No individual or population origin assignment, selfing rate, actual pollen or seed distance, realized gene flow.','Fixed cross-pool random Mendelian gamete probabilities: distinct adult genets sampled without replacement within pool; between pools disjoint. External pooled by adult counts. Single-genet reference not a fitted selfing model.','No seed-derived frequencies; adult-only MAF >=.05, common callable loci per target; VCF marker ascertainment and clone filtering previously used joint dataset. Adult grid holdout only calibration for sampled adults, not a known-parent seed control. No independent validation of joint source processing.','Per-locus marginal log score, not joint likelihood or parentage; linkage and repeated seed cores/grids limit inference. No p values. Equal grid then meadow descriptive summaries; four meadows, Lynch only three seeds. Fixed models and smoothing .01/.05; 50kb thinning reduces but does not remove linkage. No claim that higher heterozygosity means higher fitness.']}
    for eps,thin in [(.01,0),(.05,0),(.01,50000)]:
        for mode in ['seed','adult_grid_holdout']:
            k=str((mode,eps,thin));result['panels'][k]=summarize(score(X,ids,ch,pos,adult,eps,mode,thin))
    (OUT/'result.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    compact={**result,'panels':{k:{j:x for j,x in v.items() if j!='rows'} for k,v in result['panels'].items()}}
    print('GAMETE_JSON '+json.dumps(compact,allow_nan=False))
if __name__=='__main__':main()
