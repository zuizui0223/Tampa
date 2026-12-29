from pathlib import Path
import hashlib
src=Path('analysis/349_scales.py').read_bytes()
assert hashlib.sha256(src).hexdigest()=='516726dcda3001ad48c40ed24669a7657ab468cf1d9091c166f3d5b6452aec22'
exec(src.decode().split('res={')[0])
# Best & Stachowicz Fig S1 A-G, Fig 5B. Approximate readings.
extra={
 'Ampithoe sectimana':[5.5,22,0,1.8,0,1,3.4,1],
 'Caprella mutica':[3.5,46,0,.15,0,0,2.5,0],
 'Protohyale frequens':[4,9,57,.7,.5,1,1.8,0]}
cols=['dry_mg','eggs','loss_h',*foods,'tube']
panel=pd.concat([T[cols],pd.DataFrame.from_dict(extra,orient='index',columns=cols)])
# Smithsonian NEMESIS: max mm, brood interval, reported temperature C,
# feeding mode contrast (1 particle suspension, 0 epiphyte dominant), tube, account.
proxy={
 'Monocorophium acherusicum':[6,2,70,30,1,1,93590],
 'Monocorophium insidiosum':[6,1,36,30,1,1,93600],
 'Melita nitida':[12,5,51,32,0,0,93812],
 'Ampelisca abdita':[8.2,17,35,25,1,1,93329]}
core=list(panel.index)
allsp=core+list(proxy)
assert not z[allsp].isna().any().any() and z.region.nunique()==6
def run(sp,mode='main',nperm=0,data=z,lam=8,alt=False):
    n=len(sp)
    B=matrices(data,sp,mode)
    a=panel.loc[[s for s in sp if s in core]]
    X=[np.log2(a[['dry_mg']]),np.log2(a[['eggs']]),-a[['loss_h']],np.log1p(a[foods]),a[['tube']]]
    sizes=[len(a)]
    blocks=[X]
    if n>len(a):
        assert sp==allsp
        v=np.array(list(proxy.values()),float)
        broods=[36,10.2,30,26] if not alt else [12,10.2,30,26]
        blocks.append([np.log2(v[:,0:1]),np.log2(np.array(broods)[:,None]),v[:,3:4],v[:,4:5],v[:,5:6]])
        sizes.append(4)
    from scipy.linalg import block_diag
    H=block_diag(*[np.ones((m,m))/m for m in sizes])
    I=np.eye(n)
    K=[]
    for j in range(5):
        parts=[]
        for b in blocks:
            x=np.asarray(b[j],float)
            x=(x-x.mean(0))/np.where(x.std(0)>0,x.std(0,ddof=1),1)
            parts.append(x/np.sqrt(x.shape[1]))
        # common tube slope, otherwise source-specific features
        x=np.vstack(parts) if j==4 else block_diag(*parts)
        K.append(x@x.T)
    D=np.trace(B@(I-H),axis1=1,axis2=2)
    B=B/D[:,None,None]
    scores=[]; press=[]
    for m in range(32):
        k0=sum([K[i] for i in range(5) if m>>i&1],np.zeros_like(I))
        R=I-H-k0@np.linalg.inv(k0+lam*I)
        scores.append(I-H-R.T@R)
        L=R/np.diag(R)[:,None]
        press.append(np.einsum('ijk,jk->i',B,L.T@L))
    A=np.stack([sum((scores[m|1<<i]-scores[m])/(5*comb(4,m.bit_count())) for m in range(32) if not m>>i&1) for i in range(5)])
    drop=np.stack([scores[31]-scores[31^1<<i] for i in [3,4]])
    op=np.concatenate([A,drop]).reshape(7,-1).T
    obs=B.reshape(4,-1)@op
    assert np.allclose(obs[:,:5].sum(1),np.einsum('ijk,jk->i',B,scores[31]))
    out=dict(n=n,animals=int(data[sp].sum().sum()),share=obs[:,:5].tolist(),drop_diet_tube=obs[:,5:].tolist(),
        cv=(1-press[31]/press[0]).tolist(),cv_gain_diet_tube=np.stack([(press[31^1<<i]-press[31])/press[0] for i in [3,4]],1).tolist())
    if nperm:
        rng=np.random.default_rng(350)
        def stat(y):
            w=y[...,:5]
            return ((w-w.mean(-2,keepdims=True))**2).sum((-1,-2))
        null=[]
        for j in range(0,nperm,1000):
            p=np.hstack([rng.random((1000,m)).argsort(1)+sum(sizes[:i]) for i,m in enumerate(sizes)])
            null.append((B[:,p[:,:,None],p[:,None,:]].reshape(4,1000,-1)@op).transpose(1,0,2))
        u=np.concatenate(null)
        def contrast(y):
            return (y[...,5]-y[...,6])@np.array([-.5,-.5,.5,.5])
        out['contrast']=float(contrast(obs))
        out['contrast_p']=float((1+(abs(contrast(u))>=abs(contrast(obs))-1e-12).sum())/(1+nperm))
        out.update(permutations=nperm,switch_p=float((1+(stat(u)>=stat(obs)-1e-12).sum())/(1+nperm)),
                   spread_adjusted=((1+(np.ptp(u[:,:,:5],axis=1).max(1)[:,None]>=np.ptp(obs[:,:5],axis=0)-1e-12).sum(0))/(1+nperm)).tolist())
    return out
d={'base9':run(keep),'core12':run(core,nperm=50000),'proxy16':run(allsp,nperm=50000),'proxy_alt':run(allsp,alt=True),
   'presence12':run(core,'presence',20000),'unscaled12':run(core,'unscaled',20000),
   'without_ampithoe':run([s for s in core if not s.startswith('Ampithoe')]),
   'multi_region':run([s for s in core if (z.groupby('region')[s].sum()>0).sum()>1])}
assert np.allclose(d['base9']['share'],evaluate()['share'])
for s in core:d['omit '+s]=run([x for x in core if x!=s])
for r in sorted(z.region.unique()):
    t=z[z.region!=r]
    d['omit '+r]=run([s for s in core if t[s].sum()>0],data=t)
for key,o in d.items():
    print(key,o['n'],o['animals'],o.get('switch_p'),np.argmax(o['share'],axis=1))
    if key in ['core12','proxy16']:
        for k1 in ['share','drop_diet_tube','cv','cv_gain_diet_tube','spread_adjusted']: print(k1,np.round(o[k1],4))
result=dict(levels=levels,traits=names,core=panel.to_dict('index'),proxy=proxy,coverage=z.groupby('region')[allsp].sum().to_dict('index'),results=d)
Path('traits350.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
