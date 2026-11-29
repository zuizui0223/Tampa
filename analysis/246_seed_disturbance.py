#!/usr/bin/env python3
"""Same-support comparisons of seasonal SST, monthly anomalies, and tropical storm center exposure."""
import collections as C,csv,hashlib,importlib.util,io,json,math,sys,urllib.parse as P,urllib.request as U,zipfile
from pathlib import Path
import numpy as np
from netCDF4 import Dataset,num2date
from rasterio.features import geometry_mask
from rasterio.transform import from_origin
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
O=Path('seed_disturbance');O.mkdir(exist_ok=True)
spec=importlib.util.spec_from_file_location('base',Path(__file__).with_name('243_global_seed_climate.py'));base=importlib.util.module_from_spec(spec);spec.loader.exec_module(base)
ARCH='680794e7151576f9bd8cf4272a3a86555dab9075fe82cbdd01730b66164de8f1'
MONTH='https://psl.noaa.gov/thredds/ncss/grid/Datasets/noaa.oisst.v2.highres/sst.mon.mean.nc'
STORM='https://www.ncei.noaa.gov/data/international-best-track-archive-for-climate-stewardship-ibtracs/v04r01/access/csv/ibtracs.since1980.list.v04r01.csv'
Y0,Y1=1991,2020
def digest(b):return hashlib.sha256(b).hexdigest()
def fetch(url,name,cap):
    p=O/name;h=hashlib.sha256();n=0
    with U.urlopen(U.Request(url,headers={'User-Agent':'Tampa-seagrass-research/1.0','Accept-Encoding':'identity'}),timeout=100) as r,p.open('wb') as f:
        for b in iter(lambda:r.read(2**20),b''):
            n+=len(b);assert n<=cap,'download cap';f.write(b);h.update(b)
    return p,{'url':url,'bytes':n,'sha256':h.hexdigest()}
def source(path):
    p=Path(path);assert digest(p.read_bytes())==ARCH
    with zipfile.ZipFile(p) as z:
        files={}
        for name,sha in [('result.json',None),('meow.geojson','910efd1e74a51105c0917c60182ce52c6570a207fac5087ceec238bc94a47b07'),('sst.mon.ltm.1991-2020.nc','5bcb7c974b5e440466d477d209b02fa538a41f173cebe9611ab6e729c130c346')]:
            ns=[k for k in z.namelist() if Path(k).name==name];assert len(ns)==1,(name,ns)
            b=z.read(ns[0]);assert sha is None or digest(b)==sha
            files[name]=b
    d=json.loads(files['result.json']);assert d['status']=='EXECUTED' and len(d['species'])==61
    return d,json.loads(files['meow.geojson']),files['sst.mon.ltm.1991-2020.nc']
def orient(a,lat,lon):
    lon=(np.asarray(lon)+180)%360-180;lat=np.asarray(lat)
    iy=np.argsort(lat)[::-1];ix=np.argsort(lon)
    return a[...,iy,:][...,ix],lat[iy],lon[ix]
def climate_monthly():
    from concurrent.futures import ThreadPoolExecutor
    def chunk(y):
        params={'var':'sst','north':89.875,'south':-89.875,'west':0.125,'east':359.875,'horizStride':4,'time_start':f'{y}-01-01T00:00:00Z','time_end':f'{y+4}-12-01T00:00:00Z','timeStride':1,'accept':'netcdf'}
        p,meta=fetch(MONTH+'?'+P.urlencode(params),f'monthly_1deg_{y}_{y+4}.nc',70_000_000)
        with p.open('rb') as f:meta['magic_hex']=f.read(8).hex()
        print('MONTH_CHUNK '+json.dumps(meta),flush=True)
        with Dataset(p) as n:
            t=n.variables['time'];dates=num2date(t[:],t.units,calendar=getattr(t,'calendar','standard'))
            assert [(x.year,x.month) for x in dates]==[(i,m) for i in range(y,y+5) for m in range(1,13)]
            a=np.ma.filled(n.variables['sst'][:],np.nan).astype('float32')
            lat=np.asarray(n.variables['lat'][:]);lon=np.asarray(n.variables['lon'][:])
            assert a.shape==(60,len(lat),len(lon)) and n.variables['sst'].units.lower() in ('degc','degree_c','degrees_c','degree_celsius','degrees_celsius')
        return a,lat,lon,dates,meta
    with ThreadPoolExecutor(max_workers=3) as pool:chunks=list(pool.map(chunk,range(1991,2021,5)))
    lat,lon=chunks[0][1:3]
    assert all(np.array_equal(lat,z[1]) and np.array_equal(lon,z[2]) for z in chunks)
    a=np.concatenate([z[0] for z in chunks],axis=0);dates=[x for z in chunks for x in z[3]]
    meta={'chunks':[z[4] for z in chunks]}
    a,lat,lon=orient(a,lat,lon);assert np.allclose(np.diff(lat),-1) and np.allclose(np.diff(lon),1)
    assert len(lat)>=179 and len(lon)>=359
    ok=np.isfinite(a).all(0)&(a>=-3).all(0)&(a<=45).all(0)
    x=a[:,ok].reshape(30,12,-1);cl=x.mean(axis=0);ano=x-cl
    # Detrend each calendar month across years. Avoid conflating slow trend and unpredictable deviations.
    years=np.arange(30,dtype='float32')-14.5
    slope=np.sum(ano*years[:,None,None],axis=0)/np.sum(years**2)
    resid=(ano-years[:,None,None]*slope).reshape(360,-1)
    an=ano.reshape(360,-1)
    def field(v):
        b=np.full(ok.shape,np.nan,np.float32);b[ok]=v;return b
    hot=an>=1;dh=resid>=1
    sustained=np.zeros_like(hot);sustained[1:]|=hot[1:]&hot[:-1];sustained[:-1]|=hot[:-1]&hot[1:]
    fields={'seasonality_common':field(cl.max(0)-cl.min(0)),'mean_sst_common':field(cl.mean(0)),'monthly_anomaly_sd':field(np.std(an,axis=0)),'detrended_monthly_anomaly_sd':field(np.std(resid,axis=0)),'warm_anomaly_months_per_year':field(hot.sum(0)/30),'detrended_warm_months_per_year':field(dh.sum(0)/30),'sustained_warm_months_per_year':field(sustained.sum(0)/30),'trend_c_per_decade':field(slope.mean(0)*10)}
    meta.update(shape=list(a.shape),valid_cells=int(ok.sum()),first_date=str(dates[0]),last_date=str(dates[-1]))
    return fields,ok,lat,lon,meta
def region_aggregate(fields,ok,lat,lon,geo):
    dy=abs(lat[1]-lat[0]);dx=lon[1]-lon[0];tr=from_origin(lon[0]-dx/2,lat[0]+dy/2,dx,dy);w=np.broadcast_to(np.cos(np.deg2rad(lat))[:,None],ok.shape)
    out={}
    for x in geo['features']:
        name=base.norm(x['properties']['ECOREGION']);assert name not in out
        if not x['geometry']:continue
        m=geometry_mask([x['geometry']],out_shape=ok.shape,transform=tr,invert=True)&ok
        if not m.any():continue
        out[name]={'cells':int(m.sum()),**{k:float(np.average(v[m],weights=w[m])) for k,v in fields.items()}}
    return out
def xyz(lat,lon):
    a=np.deg2rad(lat);b=np.deg2rad(lon)
    return np.column_stack((np.cos(a)*np.cos(b),np.cos(a)*np.sin(b),np.sin(a)))
def storm_track(climo,geo):
    # Actual recorded tropical storm center positions, not wind footprints. No wind threshold in primary
    # because WMO wind missingness differs among basins. Named class TS refers to tropical nature.
    p,meta=fetch(STORM,'ibtracs_since1980.csv',200_000_000)
    d=C.defaultdict(list);wind=C.defaultdict(list);audit=C.Counter();ids=set();seen=set()
    with p.open(encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f);assert set(('SID','ISO_TIME','LAT','LON','NATURE','TRACK_TYPE','WMO_WIND'))<=set(reader.fieldnames)
        units=next(reader);assert not units['ISO_TIME'] or not units['ISO_TIME'][:4].isdigit()
        for r in reader:
            try:y=int(r['ISO_TIME'][:4])
            except ValueError:audit['invalid_time']+=1;continue
            if not Y0<=y<=Y1:continue
            audit['in_period']+=1
            typ=r['TRACK_TYPE'].strip().lower();audit['track_type_'+typ]+=1
            if typ!='main' or r['NATURE'].strip()!='TS':continue
            try:la=float(r['LAT']);lo=float(r['LON']);assert math.isfinite(la+lo) and -90<=la<=90
            except (ValueError,AssertionError):audit['invalid_position']+=1;continue
            key=(r['SID'],r['ISO_TIME']);assert key not in seen,key;seen.add(key)
            ids.add(r['SID']);d[y].append((la,lo));audit['tropical_main_positions']+=1
            try:
                v=float(r['WMO_WIND']);assert math.isfinite(v) and v>=0
                audit['wind_reported']+=1
                if v>=34:wind[y].append((la,lo))
            except (ValueError,AssertionError):audit['wind_missing']+=1
    assert set(d)==set(range(Y0,Y1+1)) and len(ids)>1000,audit
    with Dataset('memory',memory=climo) as n:
        a=np.ma.filled(n.variables['sst'][:],np.nan).astype('float32')
        a,lat,lon=orient(a,n.variables['lat'][:],n.variables['lon'][:])
    ok=np.isfinite(a).all(0)&(a>=-3).all(0)&(a<=45).all(0)
    # Restrict KDTree queries to ocean pixels in the exact prior regional polygons.
    tr=from_origin(lon[0]-.125,lat[0]+.125,.25,.25)
    mask=geometry_mask([x['geometry'] for x in geo['features'] if x['geometry']],out_shape=ok.shape,transform=tr,invert=True)&ok
    yy,xx=np.nonzero(mask);v=xyz(lat[yy],lon[xx])
    counts=np.zeros((3,len(v)),dtype=np.int16);wcounts=np.zeros(len(v),dtype=np.int16)
    for y,rr in sorted(d.items()):
        a=np.array(rr);near=cKDTree(xyz(a[:,0],a[:,1])).query(v,workers=2)[0]
        for i,r in enumerate((50,100,200)):counts[i]+=near<=2*np.sin(r/(2*6371.0088))
        if wind[y]:
            a=np.array(wind[y]);near=cKDTree(xyz(a[:,0],a[:,1])).query(v,workers=2)[0];wcounts+=near<=2*np.sin(100/(2*6371.0088))
    fields={}
    for i,r in enumerate((50,100,200)):
        f=np.full(mask.shape,np.nan,np.float32);f[mask]=counts[i]/30;fields['cyclone_year_fraction_'+str(r)+'km']=f
    f=np.full(mask.shape,np.nan,np.float32);f[mask]=wcounts/30;fields['reported_wind34_year_fraction_100km']=f
    assert np.all(counts[0]<=counts[1]) and np.all(counts[1]<=counts[2]) and np.all(wcounts<=counts[1])
    meta.update(audit=dict(audit),unique_storm_ids=len(ids),years=len(d),evaluated_ocean_pixels=len(v))
    # Save compact, exact selected track inputs in addition to provenance; raw source not retained in artifact.
    with (O/'selected_tropical_positions.csv').open('w') as f:
        f.write('year,lat,lon\n')
        for y,rr in sorted(d.items()):
            for la,lo in rr:f.write(f'{y},{la},{lo}\n')
    p.unlink()
    return region_aggregate(fields,mask,lat,lon,geo),meta
def join(s,reg,old,need):
    a=[]
    for x in s:
        # Fixed common region support for every metric, original classification unchanged.
        regions=[base.norm(v) for v in x['ecoregion_list']]
        z=[k for k in regions if k in reg and k in old and old[k]['n_ocean_cells']>0 and all(p in reg[k] for p in need)]
        r=x|{'new_coverage':len(z)/len(regions),'common_regions':len(z),'old_seasonality_same_regions':float(np.median([old[k]['seasonality'] for k in z])) if z else None}
        for p in need:r[p]=float(np.median([reg[k][p] for k in z])) if z else None
        a.append(r)
    return a
def comp(rows,metrics,threshold,all_range=False,oceana=False):
    d=C.defaultdict(list)
    for r in rows:
        if r['new_coverage']<threshold or not r['common_regions'] or (not all_range and r['generation_years'] is None):continue
        if not r['dormancy_class'] and not (oceana and r['genus']=='Oceana'):continue
        d[r['genus']].append(r)
    g=[{'genus':k,'family':v[0]['family'],'class':v[0]['dormancy_class'] or 'distinct','bank':v[0]['bank_class_strict'],'n':len(v),**{p:float(np.mean([x[p] for x in v])) for p in metrics}} for k,v in sorted(d.items())]
    def delta(a,p):
        x=[r[p] for r in a if r['class']=='distinct'];y=[r[p] for r in a if r['class']!='distinct']
        return float(np.mean(x)-np.mean(y)) if x and y else None
    out={'species':sum(x['n'] for x in g),'genera':len(g),'genus':g,'contrasts':{}}
    for p in metrics:
        x=[r[p] for r in g if r['class']=='distinct'];y=[r[p] for r in g if r['class']!='distinct']
        if not x or not y:continue
        out['contrasts'][p]={'distinct_mean':float(np.mean(x)),'other_mean':float(np.mean(y)),'delta':delta(g,p),'within_family':{f:delta([r for r in g if r['family']==f],p) for f in sorted(set(r['family'] for r in g))},'leave_genus_out':{r['genus']:delta([z for z in g if z['genus']!=r['genus']],p) for r in g}}
    return out
def main():
    d,geo,climo=source(sys.argv[1]);mode=sys.argv[2];res={'mode':mode,'source_archive':ARCH,'limits':['Ecoregion range memberships, not actual occupied seagrass points. Equal regional median, species within genus mean and genus equal weighting. No species-level seed-bank durations.','Monthly anomalies are not Hobday daily marine heatwaves; use absolute +1 C threshold and detrended month-specific variability, no physiological damage threshold. One degree subsampling may omit coastal cells.','Cyclone exposure means annual fraction of years in which an ocean cell is within a chosen distance of at least one recorded main tropical center; not wind, wave exposure, mortality, or irregular disturbance per bed. WMO wind subset is incomplete. No zero for missing region.','Historical seed-bank classes genus-level and confounded with lineage; 2 persistent genera, 1 transient labeled genus, not comparative statistical test. No animal dispersal data or causal adaptation inference.']}
    if mode=='monthly':
        fields,ok,lat,lon,meta=climate_monthly();r=region_aggregate(fields,ok,lat,lon,geo)
    elif mode=='cyclone':r,meta=storm_track(climo,geo)
    else:raise ValueError(mode)
    metrics=list(next(iter(r.values())).keys());metrics.remove('cells');sp=join(d['species'],r,d['regions'],metrics);metrics=['old_seasonality_same_regions']+metrics
    res.update(source=meta,region_count=len(r),regions=r,species=sp,comparisons={str((t,a,o)):comp(sp,metrics,t,a,o) for t,a,o in [(.8,False,False),(1.,False,False),(.8,True,False),(.8,False,True)]})
    (O/(mode+'_result.json')).write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
    compact={k:v for k,v in res.items() if k not in ('regions','species')}
    compact['coverage_below_80']=[{'species':x['species'],'coverage':x['new_coverage']} for x in sp if x['new_coverage']<.8]
    print('DISTURBANCE_JSON '+json.dumps(compact,allow_nan=False))
if __name__=='__main__':main()
