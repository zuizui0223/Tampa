#!/usr/bin/env python3
"""Japan Monitoring Sites 1000: annual station-level turnover, not fixed quadrat trajectories.
Pinned official OBIS source archive; explicit assessed species, random quadrats.
Biodiversity Center of Japan, Ministry of the Environment, CC BY 4.0.
"""
import collections as C,csv,datetime as D,hashlib,io,itertools,json,math,re,urllib.request as U,zipfile,xml.etree.ElementTree as E
from pathlib import Path
import numpy as np
O=Path('japan_station_turnover');O.mkdir(exist_ok=True)
URL='https://obis-open-data.s3.amazonaws.com/dwca/8b13309c-3183-42c7-af95-68a13b4562bc.zip'
HASH='670afe13728bf01e7317fc57d8276b0ebdb949309617d91c8d3c558e9457795b'
def load():
    with U.urlopen(U.Request(URL,headers={'User-Agent':'Tampa ecological research; OBIS open source archive'}),timeout=90) as f:b=f.read(30_000_001)
    assert hashlib.sha256(b).hexdigest()==HASH
    a=C.defaultdict(list);qc=C.Counter();ids=set();names={}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert sum(x.file_size for x in z.infolist())<600_000_000
        t=next(x for x in E.fromstring(z.read('meta.xml')) if x.tag.rsplit('}',1)[-1]=='core')
        fs={x.attrib['term'].rsplit('/',1)[-1]:int(x.attrib['index']) for x in t if 'term' in x.attrib and 'index' in x.attrib}
        with z.open('occurrence.txt') as f:
            rr=csv.reader(io.TextIOWrapper(f,encoding='utf-8',newline=''),delimiter=t.attrib.get('fieldsTerminatedBy','\t').replace('\\t','\t'),quotechar=t.attrib.get('fieldsEnclosedBy','"') or '"')
            for _ in range(int(t.attrib.get('ignoreHeaderLines',0))):next(rr)
            for row in rr:
                qc['raw_rows']+=1;g=lambda s:row[fs[s]]
                ident=g('occurrenceID');assert ident not in ids and ident;ids.add(ident)
                assert g('samplingProtocol')=='Percent seagrass cover measured by 50 cm by 50 cm quadrat'
                mat=re.fullmatch(r'station_number(\d+)_quadrat_number(\d+)',g('fieldNumber'),flags=re.I)
                if not mat:qc['unparsed_field_number']+=1;continue
                station,quad=map(int,mat.groups());site=g('locality');dt=g('eventDate')
                try:
                    ds=[D.date.fromisoformat(s[:10]) for s in dt.split('/')]
                    if len(ds)>2 or ds[0].year!=ds[-1].year or not 0<=(ds[-1]-ds[0]).days<=3:raise ValueError()
                    lat=float(g('decimalLatitude'));lon=float(g('decimalLongitude'));dep=float(g('minimumDepthInMeters'))
                    assert dep==float(g('maximumDepthInMeters'))
                    assert all(map(math.isfinite,[lat,lon,dep]))
                except (ValueError,AssertionError):qc['invalid_time_or_position']+=1;continue
                tax=g('scientificNameID');name=g('scientificName');assert tax and name and g('taxonRank')=='species'
                assert tax not in names or names[tax]==name;names[tax]=name
                # Preserve explicit status, do not impute cover for present records without quantity.
                status=g('occurrenceStatus').lower();assert status in ('present','absent');pr=int(status=='present')
                val=g('organismQuantity');cov=float(val) if val else None
                if cov is not None:assert 0<=cov<=100 and g('organismQuantityType')=='%coverage'
                if pr==0:
                    if cov not in (None,0):qc['absence_positive_cover_conflicts']+=1;continue
                    cov=0.
                if pr and cov is None:qc['present_missing_cover']+=1
                if pr and cov==0:qc['present_zero_cover']+=1
                a[(site,station,dt,quad)].append((tax,pr,cov,lat,lon,dep))
    assert qc['raw_rows']==190266
    return a,qc,names
def visits(a,qc):
    g=C.defaultdict(list)
    for (site,station,dt,quad),v in a.items():
        if len({r[0] for r in v})!=len(v) or len({r[3:] for r in v})!=1:qc['conflicting_quadrats']+=1;continue
        g[(site,station,dt)].append((quad,v))
    out=[]
    for (site,station,dt),v in g.items():
        if len(v)!=20 or len({x[0] for x in v})!=20:qc['station_visits_not_20_quadrats']+=1;continue
        panels={tuple(sorted(r[0] for r in x[1])) for x in v}
        if len(panels)!=1:qc['inconsistent_taxon_panels']+=1;continue
        panel=next(iter(panels));n=len(panel)
        if n<2:qc['too_few_taxa']+=1;continue
        v=sorted(v);x=np.array([[r[1] for r in sorted(z,key=lambda r:r[0])] for _,z in v],dtype=np.int16)
        cv=np.array([[r[2] if r[2] is not None else np.nan for r in sorted(z,key=lambda r:r[0])] for _,z in v],float)
        loc=np.array([z[0][3:] for _,z in v],float)
        if len(np.unique(loc[:,:2],axis=0))!=1:qc['multiple_station_positions']+=1;continue
        yr=D.date.fromisoformat(dt[:10]).year;day=D.date.fromisoformat(dt[:10])
        out.append(dict(site=site,station=station,date=dt,year=yr,day=day,panel=panel,x=x,cv=cv,lat=float(loc[0,0]),lon=float(loc[0,1]),dep=float(np.median(loc[:,2]))))
    qc['valid_20_quadrat_station_visits']=len(out)
    return out
def calc(x,y,rng,draws=3999):
    p=x.mean(0);q=y.mean(0);delta=q-p
    G=float(np.maximum(delta,0).sum());L=float(np.maximum(-delta,0).sum());obs=min(G,L)
    occ0=float((x.sum(1)>0).mean());occ1=float((y.sum(1)>0).mean())
    z=np.concatenate((x,y));n=len(x);tot=z.sum(0)
    # whole-quadrat exchangeability under no change at this station; preserves observed
    # assemblages, not a null of independent species. Random quadrats, no fixed ID pairing.
    pick=np.argsort(rng.random((draws,len(z))),axis=1)[:,:n]
    s=z[pick].sum(1);d=(tot-s)/len(y)-s/n
    mn=np.minimum(np.maximum(d,0).sum(1),np.maximum(-d,0).sum(1))
    pval=(1+int((mn>=obs-1e-9).sum()))/(draws+1)
    den=float(np.abs(p).sum()+np.abs(q).sum())
    return {'occupied_before':occ0,'occupied_after':occ1,'occupancy_difference_pp':100*(occ1-occ0),'gross_species_frequency_gain':G,'gross_species_frequency_loss':L,'balanced_gain_loss':obs,'gain_fraction_of_loss':min(G/L,1) if L else None,'bray_curtis_frequency':float(np.abs(delta).sum()/den) if den else 0.,'p_sampling_only_balanced_turnover':pval,'sampling_null_expected_balanced_turnover':float(mn.mean()),'species_delta':delta.tolist()}
def dist(a,b):
    return 111320*math.hypot(a['lat']-b['lat'],(a['lon']-b['lon'])*math.cos(math.radians((a['lat']+b['lat'])/2)))
def season(a,b):
    k=abs((D.date(2000,a['day'].month,a['day'].day)-D.date(2000,b['day'].month,b['day'].day)).days)
    return min(k,366-k)
def bh(p):
    n=len(p)
    if not n:return []
    a=np.array(p);order=np.argsort(a);s=a[order]*n/np.arange(1,n+1);s=np.minimum.accumulate(s[::-1])[::-1];q=np.empty(n);q[order]=np.minimum(s,1);return q.tolist()
def run(v):
    groups=C.defaultdict(list)
    for r in v:groups[(r['site'],r['station'],r['year'])].append(r)
    # One distinct station-date per station/year; don't arbitrarily choose repeated campaigns.
    stations=C.defaultdict(list);qc=C.Counter()
    for k,z in groups.items():
        if len(z)!=1:qc['ambiguous_station_year']+=1;continue
        stations[k[:2]].append(z[0])
    records=[]
    rng=np.random.default_rng(20261202)
    for k,z in sorted(stations.items()):
        z=sorted(z,key=lambda a:a['year'])
        for a,b in zip(z,z[1:]):
            if b['year']-a['year']!=1:qc['not_adjacent_year']+=1;continue
            if a['panel']!=b['panel']:qc['panel_changed']+=1;continue
            d=dist(a,b);sd=season(a,b);dd=abs(a['dep']-b['dep'])
            if d>100 or sd>45 or dd>1:qc['fails_position_season_depth']+=1;continue
            r=calc(a['x'],b['x'],rng)
            r.update(site=k[0],station=k[1],years=[a['year'],b['year']],distance_m=d,season_days=sd,depth_diff=dd,panel=list(a['panel']),cover_complete=bool(np.isfinite(a['cv']).all() and np.isfinite(b['cv']).all()))
            if r['cover_complete']:
                r['cover_sum_diff_pp']=float(b['cv'].sum(1).mean()-a['cv'].sum(1).mean())
            records.append(r)
    q=bh([r['p_sampling_only_balanced_turnover'] for r in records])
    for r,p in zip(records,q):r['exploratory_bh_q']=p
    def summarize(rs):
        loss=[r for r in rs if r['gross_species_frequency_loss']>1e-9]
        stable=[r for r in rs if abs(r['occupancy_difference_pp'])<=10+1e-9]
        both=[r for r in rs if r['balanced_gain_loss']>1e-9]
        strong=[r for r in rs if r['exploratory_bh_q']<=.05 and r['balanced_gain_loss']>0]
        return {'pairs':len(rs),'sites':len({r['site'] for r in rs}),'station_keys':len({(r['site'],r['station']) for r in rs}),'with_loss':len(loss),'with_loss_and_gain':len(both),'stable_recorded_occupancy_within_10pp':len(stable),'stable_occupancy_and_loss_gain':sum(r['balanced_gain_loss']>1e-9 for r in stable),'strong_balanced_turnover_bh05':len(strong),'strong_balanced_turnover_and_stable_occupancy':sum(abs(r['occupancy_difference_pp'])<=10+1e-9 for r in strong),'mean_balanced_turnover':float(np.mean([r['balanced_gain_loss'] for r in rs])) if rs else None,'mean_sampling_null_balanced_turnover':float(np.mean([r['sampling_null_expected_balanced_turnover'] for r in rs])) if rs else None,'complete_cover_pairs':sum(r['cover_complete'] for r in rs)}
    # Sensitivity subset is not new independent test; q uses main family.
    return {'audit':dict(qc),'primary':summarize(records),'exact_position':summarize([r for r in records if r['distance_m']==0]),'within_50m':summarize([r for r in records if r['distance_m']<=50]),'by_site':{s:summarize([r for r in records if r['site']==s]) for s in sorted({r['site'] for r in records})},'records':records}
if __name__=='__main__':
    a,q,names=load();v=visits(a,q);r=run(v)
    out={'source_sha256':HASH,'source_audit':dict(q),'taxon_names':names,'results':r,'limits':['20 quadrats are randomly placed each visit, never paired individual quadrats across years. Station identity from source locality/station number plus <=100m coordinate, season <=45 days, depth difference <=1m, same exact taxon panel and consecutive years. Sensitivity exact coordinate/50m.','Presence of any recorded panel member is quadrat occupancy, not meadow extent or total cover. Stable within 10 percentage points is descriptive tolerance, not equivalence test. Missing cover for present taxa not imputed, cover sum not true total cover. Balanced turnover min(gross gain, gross loss) of species frequencies is arithmetic, not proof of causal replacement.','Permutation exchanges complete observed quadrats under the sampling-only exchangeability null; spatial autocorrelation or shifting sampling footprint can violate exchangeability. BH q values exploratory; station-year transitions overlap and sites are few. No causal demographic or partner mechanism claim. No raw sample records redistributed.']}
    (O/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False,ensure_ascii=False)+'\n')
    summary={**out,'results':{k:v for k,v in r.items() if k!='records'}}
    print('JAPAN_TURNOVER_JSON '+json.dumps(summary,ensure_ascii=False,allow_nan=False),flush=True)
