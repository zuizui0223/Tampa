"""BiteMap seine paired length ratios. Whalen et al. doi:10.5061/dryad.8cz8w9gnm."""
import hashlib,json,urllib.request
from pathlib import Path
import numpy as np
import pandas as pd

url='https://raw.githubusercontent.com/mawhal/Bitemap_Whalen/2c1a72275ff781613067b3a27457b0ca5156ea60/Data/raw/seining/Bitemap_Seine_Data_20200104.csv'
src=Path('seine.csv')
if not src.exists():src.write_bytes(urllib.request.urlopen(url,timeout=60).read())
sha=hashlib.sha256(src.read_bytes()).hexdigest()
assert sha=='babf25dced413106ab1c24e4eb44196207094f70049aa2cc49df652e11a1f83a'
a=pd.read_csv(src,dtype=str,encoding='latin1').apply(lambda x:x.str.strip())
a['hab']=a['Seagrass/Unveg'].str.lower().replace({'unvegetated':'unveg'})
a['value']=pd.to_numeric(a.Length,errors='coerce')
a['taxon']=a.Genus+' '+a.Species
b=a[(a.Phylum=='Chordata')&(a['Q/PA']=='Q')&(a.Abundance=='1')&(a.value>0)&a.hab.isin(['seagrass','unveg'])].copy()
b['logL']=np.log(b.value)
clean=b[b.Notes.isna()&b['seems small'].isna()&b['seems big'].isna()]
idx=['Country','Site Name','Date']
def summarize(x):
    y=x.groupby(level=0).mean().values
    if len(y)<2:return {'blocks':len(y)}
    boot=np.random.default_rng(323).choice(y,(19999,len(y))).mean(axis=1)
    loo=(y.sum()-y)/(len(y)-1)
    return dict(blocks=len(y),smaller=int((y<0).sum()),ratio=float(np.exp(y.mean())),
                ci=np.exp(np.quantile(boot,[.025,.975])).tolist(),loo=np.exp([loo.min(),loo.max()]).tolist())
def panel(d,k,within,method='mean'):
    keys=idx+(['taxon'] if within else [])
    if within:d=d[d.taxon.str.fullmatch('[A-Z][a-z]+ [a-z]{3,}',na=False)&~d.Species.isin(['spp','unknown','unidentified'])]
    g=d.groupby(keys+['hab']).logL
    z=g.agg(method).where(g.size()>=k).unstack().dropna()
    delta=z.seagrass-z.unveg
    day=delta.groupby(level=idx).mean()
    site=day.groupby(level=idx[:2]).mean()
    return dict(pairs=len(z),dates=len(day),sites=len(site),measurements=int(g.size().unstack().loc[z.index].sum().sum()),**summarize(site)),day,delta
res=dict(source=url,sha256=sha,raw=len(a),single=len(b),clean=len(clean),panels={})
for name,d in [('clean',clean),('no_small_scale',clean[~clean.Country.isin(['Australia (QLD2)','Australia (QLD3)','France','USA (NC2)','Wales'])]),('no_NC',clean[~clean.Country.str.startswith('USA (NC')])]:
    for within in [True,False]:
        for k in [1,3,5]:
            label=f'{name}_{"species" if within else "catch"}_{k}'
            r,day,delta=panel(d,k,within)
            res['panels'][label]=r
            if name=='clean' and k==3:
                res[label]=delta.rename('log_ratio').reset_index().to_dict('records')
                res['panels'][label+'_median']=panel(d,k,within,'median')[0]
                if within:matched=day
                else:
                    both=pd.concat([matched,day],axis=1,join='inner')
                    for col in [0,1]:
                        res['panels']['common_days_'+str(col)]=dict(days=len(both),**summarize(both[col].groupby(level=idx[:2]).mean()))
# Additional checks, specified after the first descriptive estimates.
d=pd.DataFrame(res['clean_species_3'])
x=d.groupby(idx).log_ratio.mean().groupby(level=idx[:2]).mean().reset_index()
x['nation']=x.Country.str.split(' (',regex=False).str[0]
res['nation_sensitivity']=summarize(x.set_index(['nation','Site Name']).log_ratio)
res['species_count']=d.taxon.nunique()
bedurl=url.split('raw/seining/')[0]+'Environmental%20Data/BiteMap_Seagrass_bed_character.csv'
bed=Path('bed.csv')
if not bed.exists():bed.write_bytes(urllib.request.urlopen(bedurl,timeout=60).read())
assert hashlib.sha256(bed.read_bytes()).hexdigest()=='1b0f96226b36d2c9d608adc850e7b8182756f6d499fa400f0f3825289176f4a1'
h=pd.read_csv(bed,encoding='latin1')
def norm(v):return v.str.lower().str.replace('_',' ',regex=False).str.strip()
h['key']=norm(h.siteName)
x['key']=norm(x['Site Name'])
res['bed_url']=bedurl
res['structure']={}
for field in ['canopyHeight','shootDensity.m2','percentCover']:
    y=h.groupby(['Country','key'])[field].agg(lambda z:z.iloc[0] if z.nunique()==1 else None).dropna()
    match=x.merge(y.reset_index(),on=['Country','key'],validate='1:1')
    res['structure'][field]=dict(sites=len(match),blocks=match.Country.nunique(),levels=match[field].value_counts().to_dict())
assert res['species_count']==45 and len(d)==94 and len(x)==18
Path('bitemap323.json').write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
print(res['structure'],res['nation_sensitivity'])
