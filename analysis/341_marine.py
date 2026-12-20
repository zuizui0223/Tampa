import pandas as pd,numpy as np,hashlib,urllib.request,json
from pathlib import Path
def get(repo,name,h):
    p=Path(name)
    if not p.exists():p.write_bytes(urllib.request.urlopen('https://raw.githubusercontent.com/'+repo+'/'+name,timeout=90).read())
    assert hashlib.sha256(p.read_bytes()).hexdigest()==h
    return pd.read_csv(p,encoding='latin1')
repo='lillian-aoki/EelgrassEpifaunaDisease/3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517/data/input'
# Optional refresh with basemap-data-hires==2.0.0 shapely==2.2.0
import mpl_toolkits.basemap_data as bd,shapely as sh
folder=Path(next(iter(bd.__path__)))
polys=[]
with open(folder/'gshhs_f.dat','rb') as f:
    for line in (folder/'gshhsmeta_f.dat').read_text().splitlines():
        level,area,n,south,north,pos,size,tag=line.split()
        if level!='1' or float(north)<32 or float(south)>57:continue
        f.seek(int(pos))
        pts=np.frombuffer(f.read(int(size)),dtype='<f4').reshape(-1,2)
        if pts[:,0].min()<-115 and pts[:,0].max()>-135 and len(pts)>=3:
            polys.append(sh.Polygon(pts))
idx=sh.STRtree(polys)
sh.prepare(polys)
m=get(repo,'combined_site_metadata.csv','5b7d23021789e485c6f66f27ed41cbe09a0100b8432281561e177748785aa810')
xy=m.groupby(m.Region+'.'+m.SiteCode)[m.columns[10:12]].median().round(5)
xy.columns=['lat','lon']
def rays(lat,lon,dist):
    theta=np.arange(72)[:,None]*np.pi/36
    y=lat+np.cos(theta)*dist/111.2
    x=lon+np.sin(theta)*dist/(111.2*np.cos(np.radians(lat)))
    land=np.zeros_like(x,dtype=bool)
    for i in idx.query(sh.box(x.min(),y.min(),x.max(),y.max())):
        land |= sh.contains_xy(polys[i],x,y)
    return x,y,land
for s,(lat,lon) in xy.copy().iterrows():
    x,y,land=rays(lat,lon,np.arange(201)*.05)
    j,i=np.argwhere(~land.T)[0]
    print(s,j,flush=True)
    _,_,z=rays(y[i,j],x[i,j],np.arange(1,401)*.05)
    xy.loc[s,'snap_km']=j*.05
    xy.loc[s,'fetch']=np.cumprod(~z,axis=1).sum(axis=1).mean()*.05
for r in sorted(set(m.Region)):
    a=xy.loc[xy.index.str.startswith(r)]
    for v,key,model,prefix in [('wave_height','wave','','26'),('ocean_current_velocity','flow','&models=meteofrance_currents','mc')]:
        url='https://marine-api.open-meteo.com/v1/marine?latitude='+','.join(a.lat.astype(str))+'&longitude='+','.join(a.lon.astype(str))+'&hourly='+v+'&start_date=2026-06-01&end_date=2026-07-31&cell_selection=sea'+model
        p=Path(prefix+r+v)
        if not p.exists():p.write_bytes(urllib.request.urlopen(url,timeout=90).read())
        for s,e in zip(a.index,json.loads(p.read_text()),strict=True):
            assert e['hourly_units'][v]==('m' if key=='wave' else 'km/h')
            x=np.array(e['hourly'][v],float)
            assert len(x)==1464 and np.isfinite(x).all()
            lat,lon=a.loc[s,['lat','lon']]
            xy.loc[s,key+'_km']=111.2*np.hypot(lat-e['latitude'],(lon-e['longitude'])*np.cos(np.radians(lat)))
            xy.loc[s,key+'_cell']=str(e['latitude'])+'_'+str(e['longitude'])
            xy.loc[s,key]=x.mean()
            xy.loc[s,key+'90']=np.quantile(x,.90)
xy.to_csv('results/marine341.csv',index_label='site',float_format='%.8f')
print(xy.describe().round(3).T)
