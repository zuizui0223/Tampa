"""Estimate water distances among sampled sites in US regions from TIGER 2020."""
from pathlib import Path
import runpy
globals().update({k:v for k,v in runpy.run_path('analysis/370_map.py').items() if not k.startswith('_')})
tree=sh.STRtree(list(shore()))
rows=[]
for region,h in points.groupby(points.site.str[:2]):
 if region in ['AK','BC']:continue
 sx=111320*np.cos(np.deg2rad(h.lat.mean()))
 sy=111120
 for step in [50,100]:
  x0=h.lon.min()-6000/sx
  y0=h.lat.min()-6000/sy
  x1=h.lon.max()+6000/sx
  y1=h.lat.max()+6000/sy
  a=Affine.translation(x0,y0)*Affine.scale(step/sx,step/sy)
  w=rasterize(list(tree.geometries.take(tree.query(sh.box(x0,y0,x1,y1)))),out_shape=(int((y1-y0)*sy/step),int((x1-x0)*sx/step)),transform=a).astype(bool)
  idx=np.arange(w.size).reshape(w.shape)
  i,k=np.where(w[1:-1,1:-1]);i+=1;k+=1
  edges=[]
  for dy,dx in [(0,1),(1,0),(1,1),(1,-1)]:
   ok=w[i+dy,k+dx]&w[i+dy,k]&w[i,k+dx]
   edges.append((idx[i,k][ok],idx[i+dy,k+dx][ok],np.full(ok.sum(),step*np.hypot(dx,dy))))
  u,v,c=map(np.concatenate,zip(*edges))
  starts=[];snap=[]
  for r in h.itertuples():
   d=np.hypot((r.lon-x0)*sx-(k+.5)*step,(r.lat-y0)*sy-(i+.5)*step)
   starts.append(idx[i,k][d.argmin()]);snap.append(d.min())
  dist=dijkstra(csr_matrix((c,(u,v)),shape=(w.size,w.size)),directed=False,indices=starts)[:,starts]
  for j,s in enumerate(h.site):
   for l,t in enumerate(h.site):
    if l>j:rows.append([s,t,step,snap[j],snap[l],dist[j,l]/1000])
out=pd.DataFrame(rows,columns=['a','b','grid','snap_a','snap_b','km'])
print(out.query('grid==50').round(2).to_string(index=False))
out.to_csv('data/371/routes.csv',index=False,float_format='%.7g')
