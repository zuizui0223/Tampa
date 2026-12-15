"""Whalen et al., Dryad 10.5061/dryad.8cz8w9gnm. Exploratory joint habitat contrasts."""
import json,hashlib,urllib.request
from pathlib import Path
import numpy as np
import pandas as pd
base='https://raw.githubusercontent.com/mawhal/Bitemap_Whalen/2c1a72275ff781613067b3a27457b0ca5156ea60/Data/raw/'
def read(name,path,sha):
    p=Path(name)
    if not p.exists():p.write_bytes(urllib.request.urlopen(base+path,timeout=60).read())
    assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
    return pd.read_csv(p,encoding='latin1')
a=read('seine.csv','seining/Bitemap_Seine_Data_20200104.csv','babf25dced413106ab1c24e4eb44196207094f70049aa2cc49df652e11a1f83a')
s=read('sq.csv','squidpop_assays/Bitemap_Squidpop_Data_20190322.csv','b499605f06087bbb0728001573d43262f38a767489b74f25c2cdb05fdf9a75cf')
s.columns='ts lat lon date time hab other n m1 r m24 region inst p1 p24 note'.split()
s.hab=s.hab.str.strip().map({'Seagrass Meadow':'G','Seagrass':'G','Sandy Bottom':'U','Muddy Bottom':'U','Unveg':'U','unvegetated':'U'})
s=s.dropna(subset=['hab']).copy()
s.region=s.region.str.strip()
assert ((s.m1<=s.n)&(s.m24<=s.r)&(s.r>0)).all()
a=a.rename(columns={'Country':'region','Date':'date','Site Name':'site','Time':'time'})
a.site=a.site.str.strip()
a.region=a.region.str.strip()
a['hab']=a['Seagrass/Unveg'].str.lower().str.strip().map({'seagrass':'G','unveg':'U','unvegetated':'U'})
ii=a.date<100000
a.loc[ii,'date']=pd.to_datetime(a.loc[ii,'date'],unit='D',origin='1899-12-30').dt.strftime('%Y%m%d').astype(int)
a['fish']=a.Abundance.where(a.Phylum=='Chordata',0)
keys=['region','date','hab']
groups=a.groupby(keys+['site','time'])
assert groups.Distance.nunique().max()==1 and groups.Lat.nunique().max()==groups.Long.nunique().max()==1
h=groups.agg(count=('fish','sum'),dist=('Distance','first'),y=('Lat','first'),x=('Long','first')).reset_index()
assert len(a)==groups.size().sum() and h.dist.min()>0
def meters(y,x,Y,X):
    return np.hypot(y-Y,(x-X)*np.cos(np.radians((y+Y)/2)))*111195
# One assay per field group/date/habitat. Do not duplicate assay across hauls.
ss=s[~s.duplicated(keys,keep=False)].copy()
m=h.merge(ss,on=keys,validate='m:1')
m['gap']=meters(m.y,m.x,m.lat,m.lon)
def contrast(radius=500,full=False):
    z=m[m.gap<=radius].copy()
    if full:z=z[z.n==z.r]
    z=z[z.groupby(keys).site.transform('nunique')==1]
    z=z.groupby(keys+['site']).agg(fish=('count','sum'),distance=('dist','sum'),hauls=('time_x','size'),gap=('gap','max'),
        lat=('lat','first'),lon=('lon','first'),n=('n','first'),r=('r','first'),b=('m24','first'),early=('m1','first'),p=('p24','first')).reset_index()
    z['rate']=z.fish/z.distance*20
    z['log']=np.log1p(z.rate)
    z['loss']=100*z.b/z.r
    z['hour']=100*z.early/z.n
    z['raw']=np.log1p(z.fish/z.hauls)
    z['reported']=100*z.p
    w=z.set_index(['region','site','date','hab']).unstack().dropna()
    w=w[meters(w.lat.G,w.lon.G,w.lat.U,w.lon.U)<=1000]
    diff=w.xs('G',axis=1,level=1)-w.xs('U',axis=1,level=1)
    return diff,w
def collapse(d):
    return d.groupby(level=['region','site']).mean().groupby(level='region').mean()
def stats(d):
    y=collapse(d)
    rng=np.random.default_rng(324)
    ix=rng.integers(len(y),size=(19999,len(y)))
    out=dict(days=len(d),sites=len(d.groupby(level=['region','site'])),blocks=len(y))
    for key in ['log','loss','hour','raw','reported']:
        v=y[key].to_numpy()
        boot=v[ix].mean(axis=1)
        loo=(v.sum()-v)/(len(y)-1)
        out[key]=dict(mean=v.mean(),ci=np.quantile(boot,[.025,.975]).tolist(),loo=[loo.min(),loo.max()],gt=int((v>0).sum()),lt=int((v<0).sum()))
    out['joint']=int(((y.log>0)&(y.loss<0)).sum())
    out['both_up']=int(((y.log>0)&(y.loss>0)).sum())
    out['rho']=y['log'].rank().corr(y.loss.rank())
    return out
d,w=contrast()
out=dict(hauls=len(h),assays=len(s),unique_assays=len(ss),main=stats(d),region=collapse(d).reset_index().to_dict('records'))
for label,r,f in [('near',100,False),('wide',1000,False),('full',500,True)]:
    out[label]=stats(contrast(r,f)[0])
w.columns=['_'.join(x) for x in w.columns]
out['data']=w.reset_index().to_dict('records')
print(out['main'])
print(collapse(d)[['log','loss','hour']].round(2))
# Post-hoc checks of zeros, field group clustering and selection.
positive=w[(w.rate_G>0)&(w.rate_U>0)]
def ratio(x):
    v=collapse(np.log(x.rate_G/x.rate_U)).values
    ci=np.quantile(np.random.default_rng(324).choice(v,(19999,len(v))).mean(axis=1),[.025,.975])
    return dict(days=len(x),blocks=len(v),ratio=np.exp(v.mean()),ci=np.exp(ci).tolist(),higher=int((v>0).sum()))
out['positive']=ratio(positive)
out['exclude_large']=ratio(positive[(positive.rate_G<1000)&(positive.rate_U<1000)])
nat=d.reset_index()
nat.region=nat.region.str.split(' (',regex=False).str[0]
out['national']=stats(nat.set_index(['region','site','date']))
v=h.groupby(['region','site','date','hab'])[['count','dist']].sum()
allfish=np.log1p(20*v['count']/v.dist).unstack().dropna()
v=collapse(allfish.G-allfish.U)
out['all_catch']=dict(days=len(allfish),blocks=len(v),higher=int((v>0).sum()),mean=v.mean())
out['simultaneous_extremes']={str(i):int(((w.loss_G==i)&(w.loss_U==i)).sum()) for i in [0,100]}
assert len(d)==34 and len(collapse(d))==14
Path('joint324.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
print(out['positive'],out['exclude_large'],out['national']['log'],out['national']['loss'],out['all_catch'],out['simultaneous_extremes'])
