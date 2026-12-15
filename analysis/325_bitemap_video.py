"""Whalen et al., doi:10.5061/dryad.8cz8w9gnm. Video scores and wider bait assay check."""
from pathlib import Path
import json, hashlib, urllib.request
import pandas as pd
import numpy as np
def source(name,path,sha):
    f=Path(name)
    if not f.exists():
        f.write_bytes(urllib.request.urlopen('https://raw.githubusercontent.com/mawhal/Bitemap_Whalen/2c1a72275ff781613067b3a27457b0ca5156ea60/Data/raw/'+path,timeout=60).read())
    assert hashlib.sha256(f.read_bytes()).hexdigest()==sha
    return pd.read_csv(f,encoding='latin1',dtype=str).apply(lambda x:x.str.strip())
a=source('video.csv','video_data/Bitemap_Video_Data_ALL.csv','788ab6d14f37664f27901a57ef1401119bcabaaf1ce67103b7ebece059f3ac3e')
a.columns='site region lat lon hab date typ start end q genus sp length n b note'.split()
v=a[a.typ.str.lower().str.replace(' ','',regex=False)=='squidpop'].copy()
v['hab']=v.hab.str.lower().map({'seagrass':'G','unveg':'U'})
v['date']=v.date.astype(int)
v['taxon']=v.genus+' '+v.sp
v['strike']=pd.to_numeric(v.n,errors='coerce').gt(0)|v.n.eq('>1')
v['yes']=v.b.str.lower().eq('yes')
v['scored']=v.n.notna()&v.b.notna()
assert v.loc[v.n.notna()&pd.to_numeric(v.n,errors='coerce').isna(),'n'].eq('>1').all()
assert v.loc[v.yes,'strike'].all()
keys=['region','site','date']
def table(x):
    return x.groupby(keys+['hab']).agg(rows=('n','size'),starts=('start','nunique'),named=('genus','count'),scored=('scored','sum'),strike_rows=('strike','sum'),yes_rows=('yes','sum'),missing_end=('end',lambda z:z.isna().sum())).reset_index()
t=table(v)
p=t.set_index(keys+['hab']).unstack().dropna()
p.columns=['_'.join(c) for c in p.columns]
p=p.reset_index()
w=pd.DataFrame(json.loads(Path('results/joint324.json').read_text())['data'])
match=p.merge(w[keys],on=keys,validate='1:1')
out=dict(total=len(a),explicit=len(v),named=int(v.genus.notna().sum()),scored=int(v.scored.sum()),strike=int(v.strike.sum()),yes=int(v.yes.sum()),sessions=t.to_dict('records'),pairs=len(p),paired_regions=p.region.nunique(),overlap=match.to_dict('records'),removals=v.loc[v.yes,keys+['hab','taxon','n']].to_dict('records'))
out['paired_scored']=len(p[(p.scored_G>0)&(p.scored_U>0)])
out['paired_strikes']=len(p[(p.strike_rows_G>0)&(p.strike_rows_U>0)])
out['attackers']=v[v.strike].groupby(['region','hab','taxon'],dropna=False).agg(records=('n','size'),removed=('yes','sum')).reset_index().fillna('unresolved').to_dict('records')
# Expand bait assay beyond seine support. Keep unique region-date-habitat deployments.
s=source('sq.csv','squidpop_assays/Bitemap_Squidpop_Data_20190322.csv','b499605f06087bbb0728001573d43262f38a767489b74f25c2cdb05fdf9a75cf')
s.columns='ts lat lon date time hab other n m1 r m24 region inst p1 p24 note'.split()
s.hab=s.hab.map({'Seagrass Meadow':'G','Seagrass':'G','Sandy Bottom':'U','Muddy Bottom':'U','Unveg':'U','unvegetated':'U'})
s=s.dropna(subset=['hab']).copy()
for col in ['lat','lon','n','r','m1','m24']:s[col]=pd.to_numeric(s[col])
k=['region','date','hab']
s=s[~s.duplicated(k,keep=False)].copy()
s['early']=100*s.m1/s.n
s['late']=100*s.m24/s.r
b=s.set_index(k)[['lat','lon','early','late','n','r']].unstack().dropna()
gap=111195*np.hypot(b.lat.G-b.lat.U,(b.lon.G-b.lon.U)*np.cos(np.radians((b.lat.G+b.lat.U)/2)))
def analyze(z):
    d=(z.xs('G',axis=1,level=1)-z.xs('U',axis=1,level=1))[['early','late']]
    y=d.groupby(level=0).mean()
    res=dict(days=len(z),regions=len(y))
    for key in y:
        x=y[key].values
        ci=np.quantile(np.random.default_rng(325).choice(x,(19999,len(x))).mean(axis=1),[.025,.975])
        res[key]=dict(mean=x.mean(),ci=ci.tolist(),lower=int((x<0).sum()),higher=int((x>0).sum()),ties=int((x==0).sum()))
    return res
for radius in [1000,250]:
    z=b[gap<=radius]
    out[str(radius)]=analyze(z)
    if radius==1000:
        out['recovered']=analyze(z[(z.n==z.r).all(axis=1)])
        out['other_regions']=analyze(z[~z.index.get_level_values(0).isin(w.region)])
        z=z.copy()
        z.columns=['_'.join(c) for c in z.columns]
        out['assays']=z.reset_index().to_dict('records')
# Exploratory: does the other-day contrast predict a held-out day better
# than the average of other regions? Permute whole day contrasts, preserving group sizes.
def repeat(df,key):
    x=df[key+'_G']-df[key+'_U']
    x=x[x.groupby(level=0).transform('size')>=2]
    groups=x.groupby(level=0)
    pred=(groups.transform('sum')-x)/(groups.transform('size')-1)
    avg=groups.mean()
    base=(avg.sum()-groups.transform('mean'))/(len(avg)-1)
    error=lambda y: ((x-y)**2).groupby(level=0).mean()
    a,b=error(pred),error(base)
    diff=b-a
    boot=np.random.default_rng(1325).choice(diff.values,(19999,len(avg))).mean(axis=1)
    # Equal weight per region, then per ordered day pair.
    ix=pd.factorize(x.index.get_level_values(0))[0]
    M=np.eye(len(avg))[ix]
    def gain(v):
        mu=(v@M)/M.sum(axis=0)
        rest=(mu.sum(axis=1,keepdims=True)-mu[:,ix])/(len(avg)-1)
        own=((v@M)[:,ix]-v)/(M.sum(axis=0)[ix]-1)
        return (((v-rest)**2-(v-own)**2)/M.sum(axis=0)[ix]).sum(axis=1)/len(avg)
    rng=np.random.default_rng(2026)
    null=gain(rng.permuted(np.tile(x.values,(9999,1)),axis=1))
    assert np.isclose(gain(x.values[None,:])[0],diff.mean())
    mae=lambda y:(x-y).abs().groupby(level=0).mean().mean()
    return dict(own_mae=mae(pred),other_mae=mae(base),days=len(x),blocks=len(avg),own_rmse=np.sqrt(a.mean()),other_rmse=np.sqrt(b.mean()),
                mse_gain=diff.mean(),conditional_ci=np.quantile(boot,[.025,.975]).tolist(),
                exchangeable_day_p=(1+int((null>=diff.mean()).sum()))/10000,
                better=int((diff>0).sum()),worse=int((diff<0).sum()))
q=pd.DataFrame(out['assays']).set_index(['region','date'])
for name,part in [('all',q),('recovered',q[(q.n_G==q.r_G)&(q.n_U==q.r_U)]),('outside324',q[~q.index.get_level_values(0).isin(w.region)])]:
    out['repeat_'+name]={key:repeat(part,key) for key in ['early','late']}
    print(name,out['repeat_'+name])
full=q[(q.n_G==q.r_G)&(q.n_U==q.r_U)]
shared=full.groupby(level=0).size()
shared=shared[shared>=2].index
out['matched_regions_all_days']=repeat(q[q.index.get_level_values(0).isin(shared)],'late')
out['excluded_by_recovery']=sorted(set(q.groupby(level=0).size().loc[lambda x:x>=2].index)-set(shared))
print(out['matched_regions_all_days'],out['excluded_by_recovery'])
Path('video325.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
