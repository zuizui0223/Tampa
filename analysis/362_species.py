"""Decompose the observed high vs low richness contrast by taxon and check robustness."""
from pathlib import Path
exec(Path('analysis/362_release.py').read_text().split('def panel(')[0])
ref=json.loads(Path('results/release362.json').read_text())
report={}
for name,Y,env in [('NEP',V,ne),('ZEN',mat,ze)]:
    f=env.copy()
    f['p']=f.predation if name=='ZEN' else shr.gt(0).astype(float)
    f=f[f.d.gt(0)&f.epiphytes.ge(0)&f.m.ge(0)&f.p.notna()].copy()
    f['m']=np.log1p(f.m)
    a=Y.loc[f.index,Y.columns.intersection(D.index[D.builder==0])]
    a=a.loc[:,a.sum()>0]
    b=Y.loc[f.index,Y.columns.intersection(D.index[D.builder==1])]
    f[a.columns]=a.gt(0).astype(float)
    f['free_seen']=a.sum(axis=1).gt(0).astype(float)
    f['other_seen']=a.loc[:,~a.columns.str.startswith('Caprella ')].sum(axis=1).gt(0).astype(float)
    f['free_rich']=a.gt(0).sum(axis=1)
    f['free_total']=np.log2(1+a.sum(axis=1))
    f['adv']=np.log2(1+b.sum(axis=1))-f.free_total
    ys=list(a.columns)+['free_rich','free_seen','other_seen','free_total','adv']
    report[name]={}
    def design(h,g):
        x=(h.d>h.groupby(g).d.transform('median')).astype(int)
        e=(h.epiphytes>h.groupby(g).epiphytes.transform('median')).astype(int)
        return np.column_stack([x,e,x*e,h.m,h.p,h[ys]]),h[g].to_numpy(str),h.site.to_numpy(str),h.region.to_numpy(str)
    B=design(f.groupby(['region','site'],as_index=False)[ys+['m','p','d','epiphytes']].mean(),'region')
    if name=='NEP':W=design(f,'block')
    def fit(z,omit,coast):
        A,h,s,r=z
        keep=(s!=omit)&(r!=coast)
        w=demean(A[keep],h[keep])
        beta,_,rank,_=np.linalg.lstsq(w[:,:5],w[:,5:],rcond=None)
        if rank<5:return np.full((2,len(ys)),np.nan)
        return np.stack([beta[:3].sum(0),beta[2]])
    def calc(omit='',coast=''):
        b=fit(B,omit,coast)
        if name=='ZEN':return np.array([b])
        w=fit(W,omit,coast)
        return np.array([w,b,w-b])
    beta=calc()
    drops=np.array([calc(i) for i in sorted(f.site.unique())])
    err=drops.std(axis=0)*np.sqrt(len(drops)-1)*student.ppf(.975,len(drops)-1)
    leave=np.array([calc(coast=i) for i in sorted(f.region.unique())])
    for i,scale in enumerate(['between'] if name=='ZEN' else ['within','between','gap']):
        report[name][scale]={}
        for j,contrast in enumerate(['HH_LL','DID']):
            d0=report[name][scale][contrast]={}
            np.testing.assert_allclose(beta[i,j,:a.shape[1]].sum(),beta[i,j,a.shape[1]],atol=1e-8)
            for k1,y in enumerate(ys):
                v0=beta[i,j,k1];ci=err[i,j,k1]
                if y in ['free_rich','free_seen','adv','free_total'] and scale!='gap':
                    np.testing.assert_allclose(v0,ref[name]['observed'][scale][y][contrast][0],atol=1e-7)
                l=leave[:,i,j,k1];l=l[np.isfinite(l)]
                d0[y]=[round(float(n),7) if np.isfinite(n) else None for n in [v0,v0-ci,v0+ci,min(l,default=np.nan),max(l,default=np.nan),len(l)]]
Path('species362.json').write_text(json.dumps(report,allow_nan=False))
