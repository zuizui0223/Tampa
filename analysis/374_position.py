import pandas as pd,numpy as np,json
from pathlib import Path
a,h=[pd.read_csv(f+'374.csv') for f in ['grass','fine']]
assert np.allclose(a[['label','U','T']],h[['label','U','T']])
def best(g):return (g.mid<g[['quarter','tip']].min(axis=1))
q=a.valid & h.valid
r={'both':int(q.sum()),'central_both':int((q&best(a)&best(h)).sum()),'central_base':int((a.valid&best(a)).sum()),'central_fine':int((h.valid&best(h)).sum())}
for u,g in a.groupby('U'):
 mask=q & (a.U==u)
 r[str(u)]=[int(mask.sum()),int((mask&best(a)&best(h)).sum())]
for y,g in [('base',a),('fine',h)]:
 x=g[q]
 r[y]={'median':x[['quarter','mid','tip']].median().tolist(),'above_005':(x[['quarter','mid','tip']].mul(5*x.U**2,axis=0)>.05).sum().tolist()}
print(r)
Path('central374.json').write_text(json.dumps(r,indent=2))

exec(Path('analysis/374_test.py').read_text().split('R={')[0])
subset=[x for x in grass if x[1]==.066]
out={}
for label,L,kw in [('base',.15,{}),('short',.1,{}),('long',.20,{}),('damp005',.15,dict(damp=.005)),('damp05',.15,dict(damp=.05)),('cd1',.15,dict(cd=1)),('cm2',.15,dict(cm=2)),('later',.15,dict(cycles=24))]:
 h=solve([x[:3]+[L]+x[4:] for x in subset],**kw)
 g=h[h.valid]
 out[label]=[len(g),int((g.mid<g[['quarter','tip']].min(axis=1)).sum()),*g[['quarter','mid','tip']].median().tolist()]
 print(label,out[label],flush=True)
Path('position374.json').write_text(json.dumps(out,indent=2,allow_nan=False))
