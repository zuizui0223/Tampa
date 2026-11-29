#!/usr/bin/env python3
"""Global marine ecoregion climate and conservative genus-level dormancy classes.
No species-specific dormancy durations, animal dispersal rates, or physiological niches inferred."""
import collections as C,csv,hashlib,io,json,math,re,sys,urllib.parse as P,urllib.request as U
from pathlib import Path
import numpy as np
from netCDF4 import Dataset
from rasterio.features import geometry_mask
from rasterio.transform import from_origin
from scipy.stats import spearmanr
O=Path('global_seed_climate');O.mkdir(exist_ok=True)
RANGE_REF='1866988e918bf3e4e322fab9d4fb847b7ba5d115'
TRAIT_REF='a98bde68aa37d83570e301a8e44f560d552011e4'
SOURCES={'ranges':('https://raw.githubusercontent.com/ftuya/seagrass-ranges/'+RANGE_REF+'/seagrasses_ranges.txt','eceae058b0ec51d1444ba3794a7ec2ee8c08d35a'),
         'traits':('https://raw.githubusercontent.com/ftuya/Seagrass-Phylogenetic-Signature/'+TRAIT_REF+'/phylo_traits.txt','4ffbf5037b120fb950aa096e8f334cf691fa8cd2')}
NOAA='https://psl.noaa.gov/thredds/fileServer/Datasets/noaa.oisst.v2.highres/sst.mon.ltm.1991-2020.nc'
MEOW='https://services.arcgis.com/bDAhvQYMG4WL8O5o/ArcGIS/rest/services/MEOW/FeatureServer/0/query'
# Orth et al 2000 Table 1, genus-level descriptions; NOT species-level direct observations.
CLASSES={'Enhalus':'indistinct','Posidonia':'indistinct','Thalassia':'indistinct','Amphibolis':'viviparous','Thalassodendron':'viviparous','Cymodocea':'distinct','Halodule':'distinct','Halophila':'distinct','Phyllospadix':'distinct','Syringodium':'distinct','Zostera':'distinct'}
# Oceana formerly Cymodocea: primary exclude as separate modern genus, sensitivity map class only.
BANK={'Enhalus':'none','Posidonia':'none','Thalassia':'none','Amphibolis':'viviparous','Thalassodendron':'viviparous','Halodule':'persistent','Syringodium':'persistent','Phyllospadix':'transient','Zostera':'transient'}
# Cymodocea differing classifications Orth 2000 vs 2006, Halophila mixed, Zostera variable; exclude from persistence-specific primary comparison.
# Persistence analysis intentionally excludes Zostera too: species and population variation.
BANK_STRICT={k:v for k,v in BANK.items() if k not in ('Zostera',)}
def get(u,cap):
    with U.urlopen(U.Request(u,headers={'User-Agent':'Tampa-seagrass-macroecology/1.0','Accept-Encoding':'identity'}),timeout=90) as r:b=r.read(cap+1)
    assert len(b)<=cap
    return b
def save(n,b):
    (O/n).write_bytes(b);return {'file':n,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}
def q(x):
    a=np.asarray(x,float)
    return list(map(float,np.quantile(a,[.25,.5,.75]))) if a.size else None
def norm(s):return ' '.join(s.strip().casefold().split())
def source_tables():
    tables={};meta={}
    for k,(u,sha) in SOURCES.items():
        b=get(u,500000);assert hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()==sha
        meta[k]=save(k+'.tsv',b)|{'url':u,'git_blob':sha}
        tables[k]=list(csv.reader(io.StringIO(b.decode('utf-8-sig')),delimiter='\t'))
    a=tables['ranges'];h=a[0]
    assert h[:16]==['Species','Family','Area.Km2','Distribution','long.min','long.max','lat.min','lat.max','Long.average','Dif.Long','Lat.average','Area.Km2','Area','Dif.Lat','N.ecoregions','Ecoregion']
    ranges=[];audit=[]
    for x in a[1:]:
        if not any(x):continue
        assert len(x)>=16 and not any(s.strip() for s in x[16:])
        sp=x[0].strip();assert len(sp.split())==2
        ec=[s.strip() for s in x[15].split(',') if s.strip()]
        assert len(set(map(norm,ec)))==len(ec),(sp,'duplicate ecoregions')
        num=lambda j:float(x[j].replace(',','.'))
        n=int(num(14))
        if n!=len(ec):audit.append({'species':sp,'reported':n,'listed':len(ec)})
        ranges.append({'species':sp,'genus':sp.split()[0],'family':x[1].strip(),'distribution':x[3],'lat_min':num(6),'lat_max':num(7),'area_km2':num(2),'ecoregion_count_reported':n,'ecoregion_list':ec})
    assert len(ranges)==61 and len({x['species'] for x in ranges})==61
    tr=tables['traits'];assert tr[0][:4]==['Species','Min.depth','Max.depth','Generation']
    tv={x[0].replace('_',' '):float(x[3].replace(',','.')) for x in tr[1:] if x and x[0]}
    for x in ranges:x['generation_years']=tv.get(x['species'])
    return ranges,meta,audit
def climate():
    b=get(NOAA,150_000_000);meta=save('sst.mon.ltm.1991-2020.nc',b)|{'url':NOAA}
    with Dataset('memory',memory=b) as nc:
        assert nc.variables['sst'].units.lower() in ('degc','degree_c','degrees_c','degree_celsius','degrees_celsius')
        s=np.ma.filled(nc.variables['sst'][:],np.nan).astype(np.float32)
        lat=np.asarray(nc.variables['lat'][:]);lon=np.asarray(nc.variables['lon'][:])
        assert s.shape==(12,720,1440) and len(lat)==720 and len(lon)==1440
        meta['sst_units']=nc.variables['sst'].units;meta['climo_period']=getattr(nc.variables['time'],'climo_period','unknown')
    lons=((lon+180)%360)-180;ix=np.argsort(lons);iy=np.argsort(lat)[::-1]
    s=s[:,iy,:][:,:,ix];lons=lons[ix];lat=lat[iy]
    assert np.allclose(np.diff(lons),.25) and np.allclose(np.diff(lat),-.25)
    ok=np.isfinite(s).all(axis=0)&(s>=-3).all(axis=0)&(s<=45).all(axis=0)
    temp=s.mean(axis=0);amp=s.max(axis=0)-s.min(axis=0);winter=s.min(axis=0)
    return (temp,amp,winter,ok,np.cos(np.deg2rad(lat))[:,None],from_origin(float(lons[0]-.125),float(lat[0]+.125),.25,.25)),meta
def regions(cl):
    # Public ArcGIS MEOW layer, simplified 0.025 degree geometry; preserve response bytes.
    p={'where':'1=1','outFields':'ECO_CODE,ECOREGION,REALM,PROVINCE','returnGeometry':'true','outSR':'4326','maxAllowableOffset':'0.025','f':'geojson'}
    u=MEOW+'?'+P.urlencode(p);b=get(u,65_000_000);meta=save('meow.geojson',b)|{'url':u}
    j=json.loads(b);f=j['features'];assert len(f)>=230 and len(f)<=240,len(f)
    temp,amp,winter,ok,w,trans=cl;out={}
    for x in f:
        a=x['properties'];n=a['ECOREGION'];k=norm(n);assert k not in out
        if not x['geometry']:continue
        mask=geometry_mask([x['geometry']],out_shape=ok.shape,transform=trans,invert=True)&ok
        num=int(mask.sum());weights=np.broadcast_to(w,mask.shape)[mask]
        avg=lambda v:float(np.average(v[mask],weights=weights)) if num else None
        out[k]={'name':n,'code':a['ECO_CODE'],'realm':a['REALM'],'province':a['PROVINCE'],'n_ocean_cells':num,'mean_sst':avg(temp),'seasonality':avg(amp),'cold_month_sst':avg(winter)}
    return out,meta
def species(r,reg):
    out=[]
    for x in r:
        a=[];missing=[]
        for v in x['ecoregion_list']:
            key=norm(v)
            if key in reg and reg[key]['n_ocean_cells']>0:a.append(reg[key])
            else:missing.append(v)
        x=x|{'matched_ecoregions':len(a),'missing_ecoregions':missing,'coverage':len(a)/len(x['ecoregion_list']) if x['ecoregion_list'] else 0}
        for name in ['mean_sst','seasonality','cold_month_sst']:
            x[name+'_median']=float(np.median([y[name] for y in a])) if a else None
            x[name+'_q']=q([y[name] for y in a])
        x['dormancy_class']=CLASSES.get(x['genus'])
        x['bank_class_strict']=BANK_STRICT.get(x['genus'])
        out.append(x)
    return out
def compare(a,include_oceana=False,threshold=.8):
    rs=[x for x in a if x['coverage']>=threshold and x['matched_ecoregions']>=1 and (x['dormancy_class'] or (include_oceana and x['genus']=='Oceana'))]
    gd=C.defaultdict(list)
    for x in rs:gd[x['genus']].append(x)
    rows=[]
    for g,z in sorted(gd.items()):
        c=CLASSES.get(g,'distinct');rows.append({'genus':g,'family':z[0]['family'],'class':c,'bank':BANK_STRICT.get(g),'species':len(z),'mean_sst':float(np.mean([x['mean_sst_median'] for x in z])),'seasonality':float(np.mean([x['seasonality_median'] for x in z])),'cold_month':float(np.mean([x['cold_month_sst_median'] for x in z]))})
    summaries={}
    for c in ('distinct','indistinct','viviparous'):
        x=[z for z in rows if z['class']==c];summaries[c]={'genera':len(x),'species':sum(y['species'] for y in x),'seasonality_q':q([y['seasonality'] for y in x]),'mean_sst_q':q([y['mean_sst'] for y in x])}
    def diff(z):
        aa=[x['seasonality'] for x in z if x['class']=='distinct'];bb=[x['seasonality'] for x in z if x['class']!='distinct']
        return float(np.mean(aa)-np.mean(bb)) if aa and bb else None
    byfam={f:diff([x for x in rows if x['family']==f]) for f in sorted({x['family'] for x in rows})}
    return {'species':len(rs),'genera':len(rows),'genus_rows':rows,'class_summary':summaries,'equal_genus_distinct_minus_other_seasonality':diff(rows),'within_family_contrast':byfam,'leave_genus_out':{x['genus']:diff([y for y in rows if y['genus']!=x['genus']]) for x in rows}}
def main():
    ranges,src,mis=source_tables();res={'sources':src,'range_count_disagreement':mis,'range_species':len(ranges),'limits':['IUCN-derived range/MEOW list, not direct occurrence or occupied cell records. Source reported ecoregion count sometimes disagrees with enumerated list; use explicit names and report all discrepancies; no fuzzy geographical join.','NOAA 1991–2020 monthly 0.25-degree SST, area-weighted mean of within-cell annual max-minus-min over valid ocean pixels inside each MEOW polygon; broad region including offshore waters, not shallow sediment temperature or seasonal seed niche. Equal ecoregion median then equal species per genus. No measured disturbance timing or predictability.','Orth 2000 genus-level seed coat/dormancy typology, not a species-level persistence measurement. Explicitly exclude unclassified Oceana primary; sensitivity class assignment. Persistent-vs-transient differs by source and population; do not use as definitive species trait.','Only 11 genus-level units, class confounded with ancestry, no phylogenetic causal inference or adaptation claim. Within-family and genus omission diagnostics descriptive. No animal-specific dispersal observations, so no test of animal-mediated dormancy loss.']}
    print('RANGE_QC '+json.dumps({'n':len(ranges),'count_disagreement':len(mis),'genera':sorted({x['genus'] for x in ranges}),'traits_matched':sum(x['generation_years'] is not None for x in ranges)}))
    try:
        cl,cm=climate();res['sources']['noaa']=cm
        reg,rm=regions(cl);res['sources']['meow']=rm
        sp=species(ranges,reg);res['regions']=reg;res['species']=sp;res['comparisons']={str((panel,t,o)):compare([x for x in sp if panel=='all_range' or x['generation_years'] is not None],o,t) for panel in ('exact_trait_overlap','all_range') for t in (.8,1.) for o in (False,True)}
        res['status']='EXECUTED'
    except Exception as e:
        res['status']='STOP_CLIMATE_OR_JOIN';res['reason']=repr(e)
    (O/'result.json').write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
    compact={k:v for k,v in res.items() if k not in ('regions','species','range_count_disagreement')}
    compact['range_disagreement_n']=len(mis)
    if 'species' in res:compact['coverage']=[{'species':x['species'],'coverage':x['coverage'],'missing':x['missing_ecoregions']} for x in res['species'] if x['coverage']<1]
    print('CLIMATE_JSON '+json.dumps(compact,allow_nan=False))
if __name__=='__main__':main()
