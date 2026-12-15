"""ZEN2 randomized thinning, BCO-DMO 724015. Compare 24 h loss within site and position."""
import hashlib,json,urllib.request
from pathlib import Path
import numpy as np
import pandas as pd
url='https://datadocs.bco-dmo.org/dataset/724015/file/l880lRkF2gvLEO/crustacean_survival.csv'
p=Path('zen.csv')
if not p.exists():p.write_bytes(urllib.request.urlopen(url,timeout=60).read())
assert hashlib.md5(p.read_bytes()).hexdigest()=='8f101fb9b4f1da944827e3edc7df5e06'
a=pd.read_csv(p)
assert a.Status.isin([0,1]).all()
keys=['Site','Patch_location','Shoot_reduction']
g=a.groupby(keys)
assert len(g)==102 and g.Tether_no.nunique().between(6,8).all()
unit=a.groupby(keys+['Tether_no'])
assert unit.size().max()==4
def stats(d):
    x=d.to_numpy()
    ci=np.quantile(np.random.default_rng(327).choice(x,(49999,len(x))).mean(axis=1),[.025,.975])
    loo=(x.sum()-x)/(len(x)-1)
    return dict(n=len(x),mean=x.mean(),ci=ci.tolist(),loo=[loo.min(),loo.max()],higher=int((x>1e-9).sum()),lower=int((x< -1e-9).sum()))
def panel(v):
    z=100*v.unstack('Shoot_reduction')
    out={'loss_percent':z.groupby(level=0).mean().mean().to_dict()}
    for k in ['Fifty','Eighty']:
        d=(z[k]-z.Amb).unstack('Patch_location')
        out[k]=dict(overall=stats(d.mean(axis=1)),edge=stats(d.Edge),interior=stats(d.Interior),
                    interaction=stats(d.Edge-d.Interior),sites=d.to_dict('index'))
    return out
saturated=a.groupby('Site').Status.min().loc[lambda z:z==1].index
out=dict(source=url,n=len(a),events=int(a.Status.sum()),saturated=list(saturated),
         varying_initial_density=int((unit.Starting_shoot_dens.nunique()>1).sum()),
         main=panel(g.Status.mean()),equal_tether=panel(unit.Status.mean().groupby(level=keys).mean()),
         nonsaturated=panel(a[~a.Site.isin(saturated)].groupby(keys).Status.mean()),
         amphipod=panel(a[a.Taxon=='Amphipod'].groupby(keys).Status.mean()))
# Bounds assuming four trials per nominal key, assigning every unobserved outcome adversarially.
cap=g.Tether_no.nunique().unstack()*4
lo=g.Status.sum().unstack()/cap
hi=lo+(cap-g.size().unstack())/cap
out['missing_bounds_pp']={k:[100*(lo[k]-hi.Amb).mean(),100*(hi[k]-lo.Amb).mean()] for k in ['Fifty','Eighty']}
b=pd.DataFrame(json.loads(Path('results/context326.json').read_text())['rows']).dropna(subset=['height'])
var=b.groupby('region').height.nunique()
q=b[b.region.isin(var[var>1].index)].groupby(['region','height'])[['lat_G','lon_G','late']].mean().reset_index()
out['bitemap']=dict(regions=len(var),variable=q.to_dict('records'))
Path('eelgrass327.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
for k in ['main','equal_tether','nonsaturated','amphipod']:
    print(k,out[k]['loss_percent'],*[out[k][t]['overall'] for t in ['Fifty','Eighty']])
print(out['main']['Eighty']['interaction'],out['missing_bounds_pp'])
