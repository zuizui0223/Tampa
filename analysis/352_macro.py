"""Cross-scale incidence and mean positive share within matched amphipod panels."""
from pathlib import Path
import hashlib
src=Path('analysis/350_traits.py').read_bytes()
assert hashlib.sha256(src).hexdigest()=='9211d5e3c3532e0adf67516544b771018a33213b931fff835b2108c3e8a34b91'
exec(src.decode().split("d={'base9'")[0])
root=Path('data/352')
tr=pd.read_csv(root/'zen_traits.csv',index_col=0)
d=pd.read_csv(root/'zen_sites.csv',index_col=0)
coast=d.pop('coast')
assert len(d)==14 and d.shape[1]==len(tr)==48 and set(tr.index)==set(d.columns)
assert not d.isna().any().any()
db=tr.join(panel.add_prefix('best_'),how='outer')
db['zen_source']=np.where(db.index.isin(tr.index),'10.25338/B83627','')
db['best_source']=np.where(db.index.isin(panel.index),'10.1371/journal.pone.0057550.s001','')
pr=pd.DataFrame.from_dict(proxy,orient="index",columns=["max_mm","brood_min","brood_max","temperature_record_C","particle_feeding","tube","nemesis_id"])
db=db.join(pr.add_prefix("proxy_"),how="outer")
db.to_csv('amphipods352.csv',index_label='taxon')
F=['length_mm','fecundity_max','macroalgae','habit','motility']
X=tr[F].copy()
X['length_mm']=np.log2(X.length_mm)
X['fecundity_max']=X.fecundity_max.map({'Very low':1,'Low':2,'Medium':3,'High':4,'Very high':5})
X['habit']=(X.habit=='Tube/burrow dweller').astype(int)
X['motility']=(X.motility=='Swimmer').astype(int)
X=X.dropna()
def endpoints(m):
    # Empty units contribute a non-detection. Shares only at positive units.
    share=m.div(m.sum(axis=1).replace(0,np.nan),axis=0)
    return [(m>0).mean().values,share.where(m>0).mean().values]
def analyze(m,groups,minimum=1,omit_commensals=False,block=None):
    cols=X.index.intersection(m.columns)
    cols=cols[m[cols].sum().values>=minimum]
    if omit_commensals:cols=cols[~tr.loc[cols,'habit'].str.startswith('Parasite')]
    m=m[cols]
    assert not m.isna().any().any()
    n=len(cols)
    units={name:m.groupby(np.asarray(g)).sum() for name,g in groups.items()}
    Y=np.array([endpoints(u) for u in units.values()]).reshape(-1,n)
    assert np.isfinite(Y).all()
    x=X.loc[cols].to_numpy(float)
    x=(x-x.mean(0))/np.where(x.std(0)>0,x.std(0,ddof=1),1)
    assert np.all(Y.std(1)>1e-10)
    y=(Y-Y.mean(1,keepdims=True))/Y.std(1,keepdims=True)
    # Five predictors, all scaled. Coefficient importance by ridge deletion loss.
    def operator(ii):
        w=x[:,ii]
        return np.eye(n)-w@np.linalg.solve(w.T@w+(n-1)*np.eye(len(ii)),w.T)
    R=operator(list(range(5)))
    B=np.stack([operator([j for j in range(5) if j!=i]) for i in range(5)])
    ops=np.concatenate([(np.eye(n)-R@R)[None],B@B-R@R])
    def score(v):
        return np.einsum('...ij,kij->...k',v[...,None,:]*v[...,None],ops,optimize=True)/n
    def stat(a):
        q=a[...,1:].reshape(*a.shape[:-2],len(units),2,5)
        diff=q[...,0,:]-q[...,1,:]
        return np.stack([((q-q.mean(-3,keepdims=True))**2).sum((-3,-2,-1)),
                         (diff.mean(-2)**2).sum(-1),
                         ((diff-diff.mean(-2,keepdims=True))**2).sum((-2,-1))],-1)
    s=score(y)
    rng=np.random.default_rng(352)
    bs=np.zeros(n) if block is None else block.loc[cols].to_numpy()
    null=[]
    for _ in range(20):
        ix=np.tile(np.arange(n),(500,1))
        for b0 in np.unique(bs):
            j=np.where(bs==b0)[0]
            ix[:,j]=j[rng.random((500,len(j))).argsort(1)]
        null.append(stat(score(y[:,ix].transpose(1,0,2))))
    p=((np.vstack(null)>=stat(s)-1e-10).sum(0)+1)/10001
    if len(units)==1:p=[None,float(p[1]),None]
    return dict(signed_beta=(y@x@np.linalg.inv(x.T@x+(n-1)*np.eye(5))).tolist(),taxa=list(cols),sum=float(m.values.sum()),units={k:[len(u),int((u.sum(1)>0).sum())] for k,u in units.items()},
                raw=Y.tolist(),fit_and_losses=s.tolist(),p_scale_stage_interaction=list(p))
groups={'site':d.index,'area':d.index.str.split('.').str[0],'coast':coast}
ocean=coast.str.split('.').str[-1]
# Classify species by observed basin membership for a restricted permutation diagnostic.
blocks=(d.groupby(ocean).sum()>0).T@np.array([1,2])
nep=z[z.columns.intersection(tr.index)]
ng={'quadrat':z.quadrat_unique_code,'transect_visit':z.transect_unique_code,'meadow':z.site,'region':z.region}
out=dict(features=F,db_size=len(db),zen=analyze(d,groups),nep=analyze(nep,ng),
         zen_block=analyze(d,groups,block=blocks),zen20=analyze(d,groups,20),nep20=analyze(nep,ng,20),
         zen_free_tube=analyze(d,groups,omit_commensals=True),nep_free_tube=analyze(nep,ng,omit_commensals=True))
for basin in ['Atlantic','Pacific']:
    mask=ocean==basin
    out[basin]=analyze(d[mask],{j:np.asarray(g)[mask] for j,g in groups.items() if j!='coast' and (basin!='Atlantic' or j=='site')})
out['zen_no_coast']=analyze(d,{'site':d.index,'area':groups['area']})
out['zen_complete_rows']=analyze(d.iloc[:-1],{j:np.asarray(g)[:-1] for j,g in groups.items() if j!='coast'})
# Restore the original trait concepts as a separate panel. Macroalgal intake is one dietary axis.
X=pd.DataFrame(dict(mass=np.log2(panel.dry_mg),eggs=np.log2(panel.eggs),macroalgae=np.log1p(panel.rate),tube=panel.tube,heat=-panel.loss_h))
out['assay12']=analyze(z[core],ng)
out['assay9']=analyze(z[core],ng,20)
for name,r0 in list(out.items())[2:]:
    print(name,len(r0['taxa']),r0['sum'],r0['units'],r0['p_scale_stage_interaction'],np.argmax(np.array(r0['fit_and_losses'])[:,1:],1))
    if name in ['zen','nep']:print(np.round(r0['fit_and_losses'],3))
out['assay_features']=list(X.columns)
jp=pd.read_csv(root/'akkeshi.csv')
jp.columns=jp.columns.str.strip()
assert not jp.duplicated(['Treatment','Region','Sample']).any() and len(jp)==30
families='Ampithoidae Aoridae Caprellidae Corophiidae Lysianassidae Pleustidae Pontogeneiidae'.split()
out['akkeshi']={'families':families,'profiles':{}}
for name,m in [('sample',jp[families]),('sector_treatment',jp.groupby(['Region','Treatment'])[families].sum()),('sector',jp.groupby('Region')[families].sum())]:
    out['akkeshi']['profiles'][name]=[v.tolist() for v in endpoints(m)]
    print(name,np.round(endpoints(m),3))
Path('macro352.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
