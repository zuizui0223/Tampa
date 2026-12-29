"""Screen NOAA CO-OPS station inventory by date and approximate distance."""
import pandas as pd, numpy as np, json,urllib.request,hashlib
from pathlib import Path
def load(p,url):
    p=Path(p)
    if not p.exists():p.write_bytes(urllib.request.urlopen(url,timeout=65).read())
    return p
meta=load('combined_site_metadata.csv','https://raw.githubusercontent.com/lillian-aoki/EelgrassEpifaunaDisease/3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517/data/input/combined_site_metadata.csv')
assert hashlib.sha256(meta.read_bytes()).hexdigest()=='5b7d23021789e485c6f66f27ed41cbe09a0100b8432281561e177748785aa810'
m=pd.read_csv(meta,encoding='latin1')
m['site']=m.Region+'.'+m.SiteCode
m['date']=pd.to_datetime(m.SampleCollectionDate,format='%m/%d/%y').dt.strftime('%Y-%m-%d')
m=m[['site','date','TransectBeginDecimalLatitude','TransectBeginDecimalLongitude']].groupby(['site','date'],as_index=False).median()
m.columns=['site','date','lat','lon']
m['coord_source']=np.where(m.lat.notna()&m.lon.notna(),'event','site_median')
siteXY=pd.read_csv('results/marine341.csv',index_col=0)
for col in ['lat','lon']:m[col]=m[col].fillna(m.site.map(siteXY[col]))
bad=m.lon.gt(0)
m.loc[bad,'lon']=m.site[bad].map(m[~bad].groupby('site').lon.median())
m.loc[bad,'coord_source']='site_median_sign_conflict'
m=m[~(m.site.str.startswith('AK.')&m.date.str.startswith('2019'))]
z=pd.read_csv('data/355/site_data.csv',encoding='latin1')
z['date']=pd.to_datetime(z['Date.Collected'],format='%m/%d/%y').dt.strftime('%Y-%m-%d')
z=z[['Site','date','Latitude','Longitude']];z.columns=['site','date','lat','lon'];z['coord_source']='site'
m=pd.concat([m.assign(panel='NEP'),z.assign(panel='ZEN')])
m.to_csv('dates365.csv',index=False)
dfs=[]
for k in ['currents','historiccurrents','surveycurrents','wavestations']:
    d=json.loads(load(k+'.json','https://api.tidesandcurrents.noaa.gov/mdapi/prod/webapi/stations.json?type='+k).read_text())
    r=pd.DataFrame(d['WaveStationList' if k=='wavestations' else 'stations'])
    if k=='wavestations':
        r['deployed']='';r['retrieved']='';r['id']=r.partnerID
    else:r['lon']=r.lng
    dfs.append(r[['id','lat','lon','deployed','retrieved']].assign(kind=k))
s=pd.concat(dfs,ignore_index=True)
s.to_csv('inventory365.csv',index=False)
for kind in ['wave','flow']:
    near=[]
    for r in m.itertuples():
        t=s[s.kind.eq('wavestations')] if kind=='wave' else s[s.kind.ne('wavestations')&s.deployed.str[:10].le(r.date)&(s.retrieved.str[:10].ge(r.date)|s.retrieved.eq(''))]
        if len(t)==0:continue
        h=111.2*np.hypot(t.lat-r.lat,(t.lon-r.lon)*np.cos(np.radians(r.lat)))
        if not h.notna().any():continue
        j=h.idxmin()
        near.append([r.panel,r.site,r.date,t.id[j],round(h[j],3)])
    w=pd.DataFrame(near,columns=['panel','site','date','id','km'])
    w.to_csv(kind+'365.csv',index=False)
    print(kind,len(w),w.groupby('panel').km.min(),w[w.km<35].groupby(['panel','site','id']).km.min())
