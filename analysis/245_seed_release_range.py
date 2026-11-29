#!/usr/bin/env python3
"""Independent species reproductive trait extraction; exact matched range names, no missing trait imputation."""
import collections as C,csv,hashlib,io,json,math,re,sys,zipfile
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr
ARCH='0cf8d625186ee21c7a6dde61fbc0178c75dade331d1db2bbcb477435610bfb74'
HASH={'Basic Data.csv':'815938f53f2960b8f3c87ba8a8fea0686f5d95bb7d4c674ccb49995717d5b03a','Figure 4 Domest_and_Rewild.csv':'71367a4dcb4ad3d4fd7fcdc8ce8b5551508c57d9f09bc9374995bbccfc9fab12'}
def decode(b):
    for enc in ['utf-8-sig','cp1252']:
        try:return b.decode(enc)
        except UnicodeDecodeError:pass
    raise ValueError('encoding')
def read():
    b=Path(sys.argv[1]).read_bytes();assert hashlib.sha256(b).hexdigest()==ARCH
    tables={}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        for n,h in HASH.items():
            raw=z.read(next(k for k in z.namelist() if k.endswith(n)));assert hashlib.sha256(raw).hexdigest()==h
            tables[n]=list(csv.reader(io.StringIO(decode(raw)),delimiter=';'))
    return tables
def num(s):
    s=s.strip().replace(',','.')
    return float(s) if re.fullmatch(r'\d+(?:\.\d+)?',s) else None
def main():
    tables=read();basic=tables['Basic Data.csv'];fig=tables['Figure 4 Domest_and_Rewild.csv']
    assert basic[1][:7]==['Species number','Family','Species','Life cycle period yr','Above-ground seed-release','Potential seed production','Determination of potential seed production']
    assert fig[1][0]=='Species' and fig[1][3]=='Aboveground seed release'
    f={x[0].strip():x[3].strip().lower() for x in fig[2:] if len(x)>3 and re.fullmatch(r'[A-Z][a-z]+ [a-z]+',x[0].strip())}
    raw=[];excluded=[]
    for x in basic[2:]:
        if len(x)<7 or not re.fullmatch(r'[A-Z][a-z]+ [a-z]+',x[2].strip()):
            if any(y.strip() for y in x):excluded.append(x[:7])
            continue
        sp=x[2].strip();release=x[4].strip().lower();life=num(x[3]);seed=num(x[5]);typ=x[6].strip()
        raw.append({'species':sp,'genus':sp.split()[0],'family':x[1].strip(),'release':release,'life_year':life,'life_raw':x[3],'potential_seed':seed,'seed_raw':x[5],'determination':typ,'figure_release':f.get(sp)})
    assert len({x['species'] for x in raw})==len(raw)
    # Range tables pinned by independent climate script; preserve all rows and use exact spelling.
    r=list(csv.reader(io.StringIO(Path('global_seed_climate/ranges.tsv').read_text()),delimiter='\t'))
    rm={x[0].strip():x for x in r[1:] if x and x[0].strip()};assert len(rm)==61
    climate=json.loads(Path('global_seed_climate/result.json').read_text())
    cm={x['species']:x for x in climate.get('species',[])}
    rows=[]
    for x in raw:
        if x['species'] not in rm:continue
        z=rm[x['species']]
        rows.append(x|{'range_class':z[3],'lat_span':float(z[13].replace(',','.')),'area_km2':float(z[2].replace(',','.')),'seasonality':cm.get(x['species'],{}).get('seasonality_median'),'climate_coverage':cm.get(x['species'],{}).get('coverage')})
    def summary(a):
        return {'n':len(a),'genera':len({x['genus'] for x in a}),'potential_seed_median':float(np.median([x['potential_seed'] for x in a if x['potential_seed'] is not None])) if any(x['potential_seed'] is not None for x in a) else None,'life_year_median':float(np.median([x['life_year'] for x in a if x['life_year'] is not None])) if any(x['life_year'] is not None for x in a) else None,'lat_span_median':float(np.median([x['lat_span'] for x in a])) if a else None}
    z=[x for x in rows if x['release'] in ('yes','no') and (x['figure_release'] is None or x['figure_release']==x['release'])]
    comparison={k:summary([x for x in z if x['release']==k]) for k in ('yes','no')}
    # Only genera with both categories. Aboveground release is a trait, not measured dispersal or animal access.
    contrasts={}
    for g in sorted({x['genus'] for x in z}):
        gg=[x for x in z if x['genus']==g]
        if len({x['release'] for x in gg})!=2:continue
        contrasts[g]={k:summary([x for x in gg if x['release']==k]) for k in ('yes','no')}
    res={'source_archive':ARCH,'raw_species_rows':len(raw),'raw_name_exclusions':excluded,'range_matched':len(rows),'figure_and_basic_label_disagreements':[x for x in raw if x['figure_release'] is not None and x['figure_release']!=x['release']],'release_values':dict(C.Counter(x['release'] for x in raw)),'range_unmatched':[x['species'] for x in raw if x['species'] not in rm],'comparison':comparison,'within_genus':contrasts,'rows':rows,'limits':['Original 2021 compilation, potential maximum or calculated seed production rather than actual demographic rate. Strict numeric values only; inequalities/ranges left missing. No forced taxonomic synonyms, footnote labels or imputed traits. Figure and basic release label inconsistencies excluded from comparison.','Seed release position is not dispersal mode, animal consumption rate, dormancy, or realized gene flow. Cross-species distributions are descriptive; shared ancestry and sparse within-genus variation limit inference. Source paper already evaluates these traits for restoration.']}
    Path('global_seed_climate/reproductive_trait_result.json').write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
    print('RELEASE_JSON '+json.dumps({k:v for k,v in res.items() if k not in ('rows','raw_name_exclusions')},allow_nan=False))
if __name__=='__main__':main()
