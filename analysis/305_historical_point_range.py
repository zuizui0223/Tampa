#!/usr/bin/env python3
"""Historical point incidence, retaining geographically flagged occurrences."""
import collections as C, hashlib, importlib.util, io, json, math, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import subprocess
from shapely import points, make_valid
from shapely.geometry import shape
from shapely.strtree import STRtree
sp=importlib.util.spec_from_file_location('point304',Path(__file__).with_name('304_point_range_fixed_margins.py'))
m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('historical_point_range');O.mkdir(exist_ok=True)
SOURCE='https://raw.githubusercontent.com/jorgeassis/marineforestsDB/cefc7360b54607ca9252bf55cd2a0ba3be8d8211/Data/dataSeagrasses.RData.zip'
FLAGS=['flagMachineOnLand','flagMachineSuitableLightBottom','flagHumanCuratedDistribution']
CORE=['acceptedName','decimalLatitude','decimalLongitude','year','coordinateUncertaintyInMeters','sourceType']+FLAGS
def load():
    print('HIST_STAGE download start',flush=True)
    b=m.m.m.get(SOURCE,250_000_000)
    print('HIST_STAGE downloaded',len(b),hashlib.sha256(b).hexdigest(),flush=True)
    meta={'url':SOURCE,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        info=[x for x in z.infolist() if Path(x.filename).name=='dataSeagrasses.RData' and '__MACOSX' not in Path(x.filename).parts]
        assert len(info)==1 and info[0].file_size<2_000_000_000,[(i.filename,i.file_size) for i in z.infolist()]
        p=O/'input.RData'
        with z.open(info[0]) as a,p.open('wb') as f:
            import shutil;shutil.copyfileobj(a,f)
    print('HIST_STAGE native R extraction',p.stat().st_size,flush=True)
    slim=O/'slim.tsv'
    schema=O/'columns.txt'
    subprocess.run(['Rscript',str(Path(__file__).with_name('305_extract_historical.R')),str(p),str(slim),str(schema),*CORE],check=True,timeout=480)
    print('HIST_STAGE native R extracted',slim.stat().st_size,flush=True)
    df=pd.read_csv(slim,sep='\t',keep_default_na=False,na_values=['__MISSING__'],low_memory=False)
    assert len(df)>1_000_000 and set(CORE)==set(df.columns),(len(df),list(df.columns))
    meta.update(rows=len(df),columns=schema.read_text().splitlines(),object='finalDataBaseS')
    p.unlink();slim.unlink();schema.unlink()
    for x in CORE[1:5]+FLAGS:
        df[x]=pd.to_numeric(df[x],errors='coerce')
    meta['flags']={x:{str(k):int(v) for k,v in df[x].value_counts(dropna=False).items()} for x in FLAGS}
    meta['source_type_counts']={str(k):int(v) for k,v in df['sourceType'].value_counts(dropna=False).items()}
    meta['year_range']=[float(df.year.min()),float(df.year.max())]
    for k in FLAGS:
        assert set(df[k].dropna().unique())<={-1,0,1},(k,meta['flags'][k])
    print('HIST_SOURCE '+json.dumps(meta,allow_nan=False),flush=True)
    return df,meta
def locate(df,ranges,reg):
    names={x['species'] for x in ranges}
    qc={'source_rows':len(df)}
    ok=df['acceptedName'].isin(names)
    qc['exact_name_rows']=int(ok.sum());qc['exact_name_species']=int(df.loc[ok,'acceptedName'].nunique())
    qc['unmatched_names']={str(k):int(v) for k,v in df.loc[~ok,'acceptedName'].value_counts(dropna=False).items()}
    x=df.loc[ok].copy()
    v=x.decimalLatitude.between(-90,90)&x.decimalLongitude.between(-180,180)&~((x.decimalLatitude==0)&(x.decimalLongitude==0))
    x=x.loc[v].copy();qc['valid_coords']=len(x)
    ge=[];keys=[]
    for f in json.loads((m.m.m.O/'meow.geojson').read_text())['features']:
        k=m.m.m.norm(f['properties']['ECOREGION'])
        if k not in reg or not f['geometry']:continue
        g=shape(f['geometry'])
        if not g.is_valid:g=make_valid(g)
        if g.is_empty:continue
        ge.append(g);keys.append(k)
    tree=STRtree(ge)
    xy=x[['decimalLongitude','decimalLatitude']].drop_duplicates().reset_index(drop=True)
    a=xy.to_numpy(float);result=np.full(len(a),-1,int)
    print('HIST_STAGE spatial matching',len(a),flush=True)
    for i in range(0,len(a),100_000):
        b=a[i:i+100_000]
        p=tree.query(points(b[:,0],b[:,1]),predicate='covered_by')
        count=np.bincount(p[0],minlength=len(b));valid=count[p[0]]==1
        result[i+p[0,valid]]=p[1,valid]
        result[i+np.flatnonzero(count>1)]=-2
        print('HIST_STAGE spatial chunk',i+len(b),len(a),flush=True)
    qc['unique_coords']=len(xy);qc['unique_ambiguous']=int((result==-2).sum());qc['unique_unmatched']=int((result==-1).sum())
    xy['region_idx']=result
    x=x.merge(xy,on=['decimalLongitude','decimalLatitude'],validate='many_to_one')
    x=x.loc[x.region_idx>=0].copy()
    x['region']=np.asarray(keys,dtype=object)[x.region_idx.to_numpy()]
    x['cx']=np.floor((x.decimalLatitude+90)*10).astype(int)
    x['cy']=np.floor((x.decimalLongitude+180)*10).astype(int)
    qc['region_matched_records']=len(x)
    print('HIST_QC '+json.dumps(qc,allow_nan=False),flush=True)
    return x,qc
def incidence(df,after=1990,physical=True,geo=False,unc=False,ncell=1):
    mask=df.year.between(after,2018)&(df.year==np.floor(df.year))
    if physical:
        for f in FLAGS[:2]:mask&=df[f].notna()&(df[f]!=-1)
    if geo:mask&=df[FLAGS[2]].notna()&(df[FLAGS[2]]!=-1)
    if unc:mask&=df.coordinateUncertaintyInMeters.between(0,1000)
    x=df.loc[mask]
    c=x[['acceptedName','region','cx','cy']].drop_duplicates()
    g=c.groupby(['acceptedName','region'],observed=True).size()
    d=C.defaultdict(set)
    for (s,r),n in g.items():
        if n>=ncell:d[str(s)].add(str(r))
    e=c[['region','cx','cy']].drop_duplicates().groupby('region',observed=True).size().to_dict()
    return dict(d),e,{'records':len(x),'geography_flagged_records':int((x[FLAGS[2]]==-1).sum()),'geography_flag_missing':int(x[FLAGS[2]].isna().sum()),
        'species':len(d),'regions':len({r for v in d.values() for r in v}),'incidences':sum(map(len,d.values())),
        'distinct_species_region_cells':len(c),'source_type_counts':{str(k):int(v) for k,v in x.sourceType.value_counts(dropna=False).items()},
        'year_min':int(x.year.min()) if len(x) else None,'year_max':int(x.year.max()) if len(x) else None}
def main():
    ranges,src,dis=m.m.m.source_tables();reg,cm,gm=m.m.regions()
    df,meta=load();a,qc=locate(df,ranges,reg);del df
    panels={};inc={}
    # identical 304 reference: row counts and region richness fixed within thermal strata.
    for label,kw in [
        ('primary',{}),('geo_pruned',{'geo':True}),('2000_plus',{'after':2000}),
        ('all_years',{'after':1663}),('known_uncertainty_1km',{'unc':True}),
        ('three_cells',{'ncell':3}),('no_physical_flags',{'physical':False})]:
        d,e,s=incidence(a,**kw);inc[label]=d
        panels[label]=m.fixed_panel(d,reg)|{'support':s}
        if label=='primary':
            panels['primary_province']=m.fixed_panel(d,reg,province=True)|{'support':s}
            panels['primary_effort']=m.fixed_panel(d,reg,effort=e)|{'support':s}
            for w in (2,4):panels['primary_bins_'+str(w)]=m.fixed_panel(d,reg,width=w)|{'support':s}
        print('HIST_PANEL '+label+' '+json.dumps({k:v for k,v in panels[label].items() if k!='rows'},allow_nan=False),flush=True)
    d=inc['primary'];g=inc['geo_pruned']
    assert all(g.get(s,set())<=v for s,v in d.items())
    removed=sum(len(v-g.get(s,set())) for s,v in d.items())
    common=m.common(panels['primary'],panels['geo_pruned'])
    mapped={x['species']:{m.m.m.norm(k) for k in x['ecoregion_list'] if m.m.m.norm(k) in reg} for x in ranges}
    complete={x['species'] for x in ranges if len(mapped[x['species']])==len(x['ecoregion_list'])}
    panels['mapped']=m.fixed_panel(mapped,reg,complete=complete)
    # Exact-name species and coordinates match; known source overlap with mapped ranges possible.
    data={'source':meta,'point_qc':qc,'panels':panels,
        'geographic_flag_removed_incidences':removed,'geographic_pruned_common_species':common,
        'mapped_historical_common_species':m.common(panels['mapped'],panels['primary']),
        'limits':['Primary excludes land and light flags, but retains geographic flags; no manual range constraint. Geographic flags can be misidentification or floating fragments, not proof of colonization.','Reference preserves observed region richness and species counts in realm/SST strata, not sampling completeness or suitable habitat. Species and sources dependent. Province and effort proxy alter eligible taxa. No dispersal or absence inference.','Original historical data and maps may overlap. Source-specific history and sampling differ from modern citizen-science observations.']}
    (O/'results.json').write_text(json.dumps(data,indent=2,allow_nan=False,ensure_ascii=False)+'\n')
    print('HIST_RANGE_JSON '+json.dumps({**data,'panels':{k:{x:y for x,y in z.items() if x!='rows'} for k,z in panels.items()}},allow_nan=False),flush=True)
if __name__=='__main__':main()
