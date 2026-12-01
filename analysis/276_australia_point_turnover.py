#!/usr/bin/env python3
"""Australia-wide recorded species turnover, explicit P/A and exact point support.
Exploratory independent geographic extension, NOT individual survival, species interaction causality, or complete meadow disappearance.
Data: IMOS, Australian Seagrass Occurrence - Aggregated data product (1967 - ongoing), CC BY-NC 4.0.
Data was sourced from Australia's Integrated Marine Observing System (IMOS) - IMOS is enabled by the National Collaborative Research Infrastructure strategy (NCRIS).
Only aggregates are released, not raw data.
"""
import collections as C, hashlib, json, math, os, pathlib, sys, re
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import boto3
from botocore import UNSIGNED
from botocore.config import Config
ROOT='aggregated_seagrass_nonqc.parquet/'
BUCKET='aodn-cloud-optimised'
S3='s3://'+BUCKET+'/'+ROOT
OUT=pathlib.Path('australia_turnover');OUT.mkdir(exist_ok=True)
COLS=['datasetName','sourceID','startYear','startMonth','startDay','endYear','endMonth','endDay','footprintWKT','decimalLatitude','decimalLongitude','scientificName','scientificNameID','taxonRank','taxonomicStatus','occurrenceStatus']
GENERA=set('Amphibolis Cymodocea Enhalus Halodule Halophila Heterozostera Posidonia Syringodium Thalassia Thalassodendron Zostera'.split())
def dump(name,x):
    (OUT/name).write_text(json.dumps(x,indent=2,allow_nan=False,default=str)+'\n')
def acquire():
    s=boto3.client('s3',region_name='ap-southeast-2',config=Config(signature_version=UNSIGNED,retries={'max_attempts':3,'mode':'standard'}))
    items=[]
    for page in s.get_paginator('list_objects_v2').paginate(Bucket=BUCKET,Prefix=ROOT):
        items.extend(o for o in page.get('Contents',[]) if o['Key'].endswith('.parquet'))
    assert 0<len(items)<=150 and sum(o['Size'] for o in items)<2_000_000_000
    rows=[];manifest=[];schemas=[]
    for j,o in enumerate(sorted(items,key=lambda o:o['Key'])):
        f=OUT/'source_tmp.parquet'
        s.download_file(BUCKET,o['Key'],str(f))
        assert f.stat().st_size==o['Size']
        h=hashlib.sha256(f.read_bytes()).hexdigest()
        p=pq.ParquetFile(f); names=set(p.schema_arrow.names)
        assert set(COLS)<=names, sorted(set(COLS)-names)
        d=p.read(columns=COLS).to_pandas()
        assert len(d)==p.metadata.num_rows
        manifest.append(dict(key=o['Key'],bytes=o['Size'],etag=o['ETag'],sha256=h,rows=len(d)))
        schemas.append(str(p.schema_arrow.remove_metadata()))
        rows.append(d);f.unlink()
        print('ACQUIRED',j+1,len(d),o['Key'],flush=True)
    dump('manifest.json',{'source':S3,'files':manifest,'schemas':sorted(set(schemas))})
    return pd.concat(rows,ignore_index=True)
def audit_clean(d):
    a={'raw_rows':len(d),'source_datasets':int(d.datasetName.nunique()),'source_names':d.datasetName.value_counts().to_dict(),'ranks':d.taxonRank.value_counts(dropna=False).to_dict(),'statuses':d.occurrenceStatus.value_counts(dropna=False).to_dict(),'taxonomic_status':d.taxonomicStatus.value_counts(dropna=False).to_dict(),'geometry':d.footprintWKT.astype(str).str.extract(r'^\s*([A-Za-z]+)',expand=False).str.upper().value_counts().to_dict()}
    q=d[d.footprintWKT.astype(str).str.match(r'^\s*POINT\s*\(',case=False,na=False)].copy();a['point_rows']=len(q)
    q=q[q.taxonRank.astype(str).str.lower().eq('species')&q.taxonomicStatus.astype(str).str.lower().eq('accepted')&q.scientificName.astype(str).str.split().str[0].isin(GENERA)&q.occurrenceStatus.astype(str).str.lower().isin(['present','absent'])].copy();a['accepted_species_point_explicit_rows']=len(q)
    # Exact point footprint, not centroid of an area. Reject ranged dates and unknown months.
    q=q[q.startYear.between(1967,2026)&q.startMonth.between(1,12)&q.endYear.isna()&q.endMonth.isna()&q.endDay.isna()&q.datasetName.notna()&q.sourceID.notna()&q.scientificNameID.notna()&q.decimalLatitude.between(-50,-5)&q.decimalLongitude.between(100,160)].copy()
    a['eligible_calendar_rows']=len(q)
    if q.empty:return [],a
    q['year']=q.startYear.astype(int);q['month']=q.startMonth.astype(int)
    # WKT text must contain exactly two numeric coordinates; canonical numeric tuple, no rounding.
    xy=q.footprintWKT.str.extract(r'^\s*POINT\s*\(\s*([-+0-9.eE]+)\s+([-+0-9.eE]+)\s*\)\s*$',flags=re.I)
    q['x']=pd.to_numeric(xy[0],errors='coerce');q['y']=pd.to_numeric(xy[1],errors='coerce')
    q=q[q.x.between(100,160)&q.y.between(-50,-5)&((q.x-q.decimalLongitude).abs()<1e-4)&((q.y-q.decimalLatitude).abs()<1e-4)].copy()
    a['point_coordinate_agreement_rows']=len(q)
    # Source ID audit: allow sourceID across distinct dates, but reject same ID+date split over locations.
    idkey=['datasetName','sourceID','year','month','startDay']
    g=q.groupby(idkey,dropna=False,sort=False)
    bad=g[['x','y']].transform('nunique').max(axis=1)>1
    a['source_id_date_coordinate_conflict_rows']=int(bad.sum())
    q=q[~bad].copy()
    q['pa']=q.occurrenceStatus.str.lower().eq('present').astype(int)
    q['taxon']=q.scientificNameID.astype('int64')
    a['species_names']=q[['taxon','scientificName']].drop_duplicates().sort_values('taxon').to_dict('records')
    # Do not pool complementary taxon lists across different source samples.
    # A site-month is eligible only if every underlying source-ID/date sample
    # gives exactly the same explicit species panel and recorded presence set.
    import itertools
    keys=['datasetName','x','y','year','month']
    q['day']=q.startDay.fillna(0).astype(int)
    t=q.groupby(keys+['sourceID','day','taxon'],sort=True,dropna=False).pa.agg(['min','max']).reset_index()
    ledger={};bad=set();sample_n=0;discordant_samples=0
    for k,rows in itertools.groupby(t.itertuples(index=False,name=None),key=lambda r:r[:7]):
        site=k[:5];v=list(rows);sample_n+=1
        if any(r[8]!=r[9] for r in v):
            bad.add(site);discordant_samples+=1;continue
        panel=tuple(sorted(int(r[7]) for r in v));pos=tuple(sorted(int(r[7]) for r in v if r[8]==1))
        state=(panel,pos)
        if site in ledger and ledger[site]!=state:bad.add(site)
        else:ledger[site]=state
    a['source_id_date_samples']=sample_n
    a['internally_discordant_samples']=discordant_samples
    a['conflicting_point_month_visits']=len(bad)
    visits=[(k,p,s) for k,(p,s) in ledger.items() if k not in bad and len(p)>=2]
    a['visits_two_or_more_explicit_species']=len(visits)
    a['distinct_points_with_eligible_visit']=len({k[:3] for k,_,_ in visits})
    a['datasets_with_eligible_visits']=len({k[0] for k,_,_ in visits})
    return visits,a
def contrasts(rows,key,outcome,exposure):
    # Keep exact common strata with both exposure levels. Equal source weight;
    # stratum weights harmonic support, not raw counts alone.
    z=C.defaultdict(lambda:[[0,0],[0,0]])
    for r in rows:
        a=int(exposure(r));y=int(outcome(r));v=z[key(r)][a];v[0]+=1;v[1]+=y
    ds=C.defaultdict(list)
    for k,(a,b) in z.items():
        if min(a[0],b[0])<3:continue
        ds[k[0]].append((a[0],a[1],b[0],b[1]))
    summaries={}
    for k,v in ds.items():
        A=np.array(v,float);n0,y0,n1,y1=A.T
        w=n0*n1/(n0+n1);diff=y1/n1-y0/n0
        summaries[k]={'strata':len(v),'n0':int(n0.sum()),'n1':int(n1.sum()),'weighted_risk_difference':float(np.average(diff,weights=w))}
    vals=np.array([v['weighted_risk_difference'] for v in summaries.values()])
    o={'sources':len(vals),'source_results':summaries}
    if len(vals):
        o['equal_source_risk_difference']=float(vals.mean());o['positive_sources']=int((vals>0).sum())
    if len(vals)>=5:
        rng=np.random.default_rng(20261201); b=vals[rng.integers(len(vals),size=(20000,len(vals)))].mean(1)
        o['descriptive_source_bootstrap95']=np.quantile(b,[.025,.975]).tolist()
        o['leave_one_source_range']=[float(((vals.sum()-vals)/(len(vals)-1)).min()),float(((vals.sum()-vals)/(len(vals)-1)).max())]
    return o
def panel(visits,maxgap):
    by=C.defaultdict(list)
    for (d,x,y,yr,mo),p,s in visits:by[(d,x,y,mo)].append((yr,p,s))
    rows=[]; focal=[]
    for (d,x,y,mo),vv in by.items():
        vv.sort(key=lambda v:v[0])
        for (a,p,s),(b,p2,t) in zip(vv,vv[1:]):
            if not 1<=b-a<=maxgap or p!=p2 or not s:continue
            s0=set(s);t0=set(t);loss=s0-t0;gain=t0-s0
            r=(d,x,y,mo,a,b,p,s,t,bool(loss),bool(gain),bool(t),len(s),len(t),len(loss),len(gain),bool(s0&t0))
            rows.append(r)
            for tax in s:
                focal.append((d,mo,a,b,p,tax,len(s)>1,tax in t0))
    summary={}
    grouped=C.defaultdict(list)
    for r in rows:grouped[r[0]].append(r)
    for d,rs in sorted(grouped.items()):
        ls=[r for r in rs if r[9]]
        summary[d]={'pairs':len(rs),'points':len({r[1:3] for r in rs}),'any_species_loss':len(ls),'species_loss_with_other_recorded_species_retained_or_gained':sum(r[11] for r in ls),'species_loss_with_original_species_remaining':sum(r[16] for r in ls),'species_loss_with_gain':sum(r[10] for r in ls),'complete_recorded_panel_loss':sum(not r[11] for r in rs),'any_gain':sum(r[10] for r in rs)}
    out={'pairs':len(rows),'points':len({r[:3] for r in rows}),'sources':len(summary),'focal_present_transitions':len(focal),'source_counts':summary}
    out['pooled_counts']={k:sum(v[k] for v in summary.values()) for k in ['any_species_loss','species_loss_with_other_recorded_species_retained_or_gained','species_loss_with_original_species_remaining','species_loss_with_gain','complete_recorded_panel_loss','any_gain']}
    # Gain requires at least one initially absent species. Compare sites with same
    # exact initial set, recorded species panel, year pair, month and source.
    out['gain_given_loss_contrast']=contrasts([r for r in rows if len(r[7])<len(r[6])],lambda r:(r[0],r[3],r[4],r[5],r[6],r[7]),lambda r:r[10],lambda r:r[9])
    # Is focal presence more often retained when other named species were present?
    # Same observed panel/focal taxon/time/source; not a causal neighbor effect.
    out['focal_retention_cooccurrence_contrast']=contrasts(focal,lambda r:r[:6],lambda r:r[7],lambda r:r[6])
    return out
def selftest():
    # Same exact point and species panel; one focal disappears, the other gains.
    v=[(('A',150.,-20.,2000,1),(1,2),(1,)),(('A',150.,-20.,2001,1),(1,2),(2,)),(('A',151.,-20.,2000,1),(1,2),(1,)),(('A',151.,-20.,2001,1),(1,3),(3,))]
    o=panel(v,1)
    assert o['pairs']==1 and o['pooled_counts']['any_species_loss']==1 and o['pooled_counts']['species_loss_with_gain']==1 and o['pooled_counts']['complete_recorded_panel_loss']==0 and o['pooled_counts']['species_loss_with_original_species_remaining']==0
if __name__=='__main__':
    selftest()
    d=acquire();visits,a=audit_clean(d);del d
    dump('audit.json',a)
    o={'source':S3,'audit':a,'primary_annual':panel(visits,1),'sensitivity_1_to_3_years':panel(visits,3),'limits':['Only explicitly assessed accepted species, point geometries, known month, no ranged dates; exact point and month revisits with identical observed taxon panel, no implied absence. Survey/site detection and effort not controlled; no biological extinction, recruitment, or true whole-meadow disappearance claim.','Initial occupation defined only among retained named species. Excluded Ruppia, unaccepted names and polygons. Conflict visits excluded, no centroid matching.','Conditional association of co-occurrence and retention, and synchronous loss/gain, cannot distinguish shared environment, detection or interaction. Multiple visits and taxa are dependent; source-level bootstrap conditional on observed datasets, not random global replication.','No pollination, animal abundance, biomass, or reproductive pathway identification. No source raw files distributed.']}
    dump('results.json',o);print('TURNOVER_JSON '+json.dumps(o,allow_nan=False,default=str),flush=True)
