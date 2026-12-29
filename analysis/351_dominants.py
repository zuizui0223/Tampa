from pathlib import Path
import hashlib
src=Path('analysis/350_traits.py').read_bytes()
assert hashlib.sha256(src).hexdigest()=='9211d5e3c3532e0adf67516544b771018a33213b931fff835b2108c3e8a34b91'
exec(src.decode().split("d={'base9'")[0])
targets=['Caprella laeviuscula','Photis brevipes']
sp14=core+targets
assert not z[sp14].isna().any().any()
counts=z.groupby('region')[sp14].sum().astype(int)
assert list(counts[targets].sum())==[6229,6165]
pairs=np.array(list(product(range(12),repeat=2)))
# Each scenario appends two observed life-history triples and two independently
# selected diet profiles. No assignment is an estimate of the unknown values.
def kernel(x):
    x=(x-x.mean(1,keepdims=True))/x.std(1,ddof=1,keepdims=True)
    return x@x.transpose(0,2,1)/x.shape[2]
def extend(x):
    return kernel(np.concatenate([np.broadcast_to(x,(144,*x.shape)),x[pairs]],1))
life=sum(extend(x) for x in [np.log2(panel[['dry_mg']].values),np.log2(panel[['eggs']].values),panel[['loss_h']].values.astype(float)])
diet=extend(np.log1p(panel[foods].values))
order=np.array(list(product(range(144),repeat=2)))
def ridge(k):
    r=8*np.linalg.inv(k+8*np.eye(k.shape[-1]))
    return r@r
def calc(tube):
    t=kernel(np.r_[panel.tube.values,tube][None,:,None])
    losses=[]
    for batch in np.array_split(order,36):
        i,j=batch.T
        both=life[i]+diet[j]+t
        r=ridge(both)
        losses.append(np.stack([ridge(life[i]+t)-r,ridge(life[i]+diet[j])-r],1))
    return np.concatenate(losses)
def summary(v):
    dif=v[:,:,0]-v[:,:,1]
    s=dif@[-.5,-.5,.5,.5]
    flip=(dif[:,:2]<0).all(1)&(dif[:,2:]>0).all(1)
    return dict(n=len(v),positive=int((s>0).sum()),full_reversal=int(flip.sum()),
                range_and_median=np.quantile(s,[0,.5,1]).tolist(),
                median_losses=np.median(v,axis=0).tolist(),diet_larger=(dif>0).sum(0).tolist())
def assess(op,data=z,mode='main',subset=None):
    b=matrices(data,sp14,mode)
    v=np.einsum('ntij,lij->nlt',op,b,optimize=True)
    return summary(v if subset is None else v[subset])
op=calc([0,1])
# Check a single scenario against 350, retaining no synthetic rows.
panel.loc[targets[0]]=panel.iloc[0].copy()
panel.loc[targets[1]]=panel.iloc[0].copy()
panel.loc[targets[0],'tube']=0
core=sp14
assert np.allclose(run(sp14)['drop_diet_tube'],np.einsum('tij,lij->lt',op[0],matrices(z,sp14,'main')))
core=core[:-2]
panel=panel.loc[core].copy()
cap,pho=pairs[order[:,1]].T
matches=np.isin(cap,[2,10]) & (panel.det.values[pho]>0)
out={'counts':counts.to_dict('index'),'order':sp14,'grid':assess(op),
    'presence':assess(op,mode='presence'),'unscaled':assess(op,mode='unscaled'),
    'restricted_diets':assess(op,subset=matches),
    'linked_profiles':assess(op,subset=order[:,0]==order[:,1]),
    'omit_region':{r:assess(op,z[z.region!=r]) for r in counts.index if (counts.drop(r).sum()>0).all()},
    'alternative_photis_no_tube':assess(calc([0,0]))}
# Observed contrasts in the two abundance profiles without any trait assignments.
def compare(data,mode):
    b=matrices(data,sp14,mode)
    a=b[:,-2:,-2:]
    return (a[:,0,1]/np.sqrt(a[:,0,0]*a[:,1,1])).tolist()
out['centered_cosine']={mode:compare(z,mode) for mode in ['main','presence']}
for label,v in out.items():
    if 'n' in v:print(label,v['positive'],v['n'],v['full_reversal'],np.round(v['range_and_median'],4),v['diet_larger'])
print(out['centered_cosine'],out['grid']['median_losses'])
# Paired differences. Site cluster bootstrap within region. Includes paired zeros.
def paired(data):
    tmp=data.copy()
    tmp['alga']=np.log2(1+tmp['Macroalgae.WetMass.g'])
    tmp['grass']=np.log2(1+tmp['Seagrass.WetMass.g'])
    tmp[targets]=np.log2(tmp[targets]+.5)
    idx=['region','site',k]
    group=tmp.sort_values('quadrat_unique_code').groupby(idx)[['alga','grass']+targets]
    diff=group.last()-group.first()
    diff['difference']=diff[targets[1]]-diff[targets[0]]
    X=diff.to_numpy()
    ss=np.stack([g.values.T@g.values for _,g in diff.groupby(level=['region','site'])])
    regions=diff.groupby(level=['region','site']).size().index.get_level_values(0).to_numpy()
    def fit(s):
        return np.linalg.solve(s[...,:2,:2],s[...,:2,2:])
    rng=np.random.default_rng(351)
    boot=np.zeros((5000,5,5))
    for reg in sorted(set(regions)):
        v=ss[regions==reg]
        boot+=v[rng.integers(len(v),size=(5000,len(v)))].sum(1)
    return dict(rows=['macroalgae','seagrass'],columns=targets+['Photis minus Caprella'],
      n=len(diff),sites=len(ss),slope=fit(X.T@X).tolist(),interval=np.quantile(fit(boot),[.025,.975],axis=0).tolist(),
      omit={reg:fit(ss[regions!=reg].sum(0)).tolist() for reg in sorted(set(regions))})
out['paired']=paired(z)
out['paired_presence_counts']={s:int((z.groupby(k)[s].sum()>0).sum()) for s in targets}
print(out['paired'],out['paired_presence_counts'])
Path('dominants351.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
