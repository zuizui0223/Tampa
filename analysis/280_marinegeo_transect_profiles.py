#!/usr/bin/env python3
"""Independent MarineGEO observational comparison at transect level.
Cover quadrats and destructive epifauna samples are different supports.
Use pinned original archive; recorded taxon profiles, no inferred true absence.
"""
import collections as C,csv,datetime as D,hashlib,io,itertools,json,math,re,urllib.request as U,zipfile,xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
O=Path('marinegeo_joint');O.mkdir(exist_ok=True)
URL='https://ipt-obis.gbif.us/archive.do?r=marinegeo-seagrass-monitoring'
HASH='d54938eed357e27ebd456dfd7d50c0506e60e8345b524809711b91f8c0cee29e'
GENERA=set('Amphibolis Cymodocea Enhalus Halodule Halophila Heterozostera Posidonia Syringodium Thalassia Thalassodendron Zostera'.split())
def tag(x):return x.tag.rsplit('}',1)[-1]
def get():
    with U.urlopen(U.Request(URL,headers={'User-Agent':'Tampa public ecological data research'}),timeout=60) as f:b=f.read(30_000_001)
    assert hashlib.sha256(b).hexdigest()==HASH,'source changed'
    out={}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        root=ET.fromstring(z.read('meta.xml'))
        for t in root:
            if tag(t) not in ('core','extension'):continue
            loc=next(x.text for x in t.iter() if tag(x)=='location')
            fs={int(x.attrib['index']):x.attrib.get('term','').rsplit('/',1)[-1] for x in t if tag(x)=='field' and 'index' in x.attrib}
            r=csv.reader(io.StringIO(z.read(loc).decode('utf-8')),delimiter=t.attrib.get('fieldsTerminatedBy','\t').replace('\\t','\t'),quotechar=t.attrib.get('fieldsEnclosedBy','"') or '"')
            for _ in range(int(t.attrib.get('ignoreHeaderLines',0))):next(r)
            out[loc]=[{f:row[i] for i,f in fs.items()} for row in r]
    return out
def uniq(a,k):
    out={}
    for x in a:
        assert x[k] not in out and x[k]
        out[x[k]]=x
    return out
def mean(x):return float(np.mean(x))
def bc(a,b):
    ks=set(a)|set(b);den=sum(a.get(k,0)+b.get(k,0) for k in ks)
    return sum(abs(a.get(k,0)-b.get(k,0)) for k in ks)/den if den else None
def relative(a):
    den=sum(a.values());return {k:v/den for k,v in a.items()} if den>0 else {}
def run(raw):
    e=uniq(raw['event.txt'],'eventID');o=uniq(raw['occurrence.txt'],'occurrenceID')
    p={k:v for k,v in e.items() if not v['parentEventID']}
    assert len(e)==492 and len(o)==2534 and len(p)==42
    child=C.defaultdict(list);occ=C.defaultdict(list);measure=C.defaultdict(list)
    for k,v in e.items():
        if v['parentEventID']:
            assert v['parentEventID'] in p;child[v['parentEventID']].append(k)
    for k,v in o.items():
        assert v['eventID'] in e;occ[v['eventID']].append(k)
    for v in raw['extendedmeasurementorfact.txt']:
        assert v['occurrenceID'] in o;measure[v['occurrenceID']].append(v)
    a=C.Counter();records=[];siteprofiles=[]
    for k,parent in p.items():
        mat=re.fullmatch(r'MarineGEO:([^:]+)_seagrass_(\d{4}):([^:]+):(\d+)',k)
        if not mat:a['parent_parse_failed']+=1;continue
        region,year,site,transect=mat.groups()
        plants=[];fauna=[];mixed=0
        for q in child[k]:
            cv={};fv={};types=set();animal_records=0
            for i in occ[q]:
                t=o[i];tax=t['scientificNameID'];name=t['scientificName'];present=t['occurrenceStatus']=='present'
                for v in measure[i]:
                    typ=v['measurementType'];unit=v['measurementUnit'];x=float(v['measurementValue'])
                    assert math.isfinite(x) and x>=0
                    types.add(typ)
                    if typ=='percentCover' and unit=='Percent' and t['taxonRank']=='species' and name.split()[0] in GENERA:
                        assert x<=100 and (present==(x>0))
                        assert tax not in cv;cv[tax]=x
                    if typ=='epifaunaAbundance' and unit=='number g-1 macrophyte' and t['kingdom']=='Animalia':
                        animal_records+=1
                        # Species-only detected profile; high-rank records not pooled or treated as species.
                        if t['taxonRank']=='species':
                            assert tax not in fv;fv[tax]=x
            if 'percentCover' in types and 'epifaunaAbundance' in types:mixed+=1
            if 'percentCover' in types:
                # Empty named cover profile remains zero named-seagrass cover, not verified
                # absence of all macrophytes or unlisted species.
                plants.append(cv)
            if 'epifaunaAbundance' in types and animal_records:
                fauna.append(fv)
        pc=C.Counter();fc=C.Counter()
        for z in plants:pc.update(z)
        for z in fauna:fc.update(z)
        pc={k:v/len(plants) for k,v in pc.items() if v>0}
        fc={k:v/len(fauna) for k,v in fc.items() if v>0}
        r={'region':region,'year':int(year),'site':site,'transect':int(transect),'date':parent['eventDate'],'cover_samples':len(plants),'fauna_samples':len(fauna),'joint_child_events':mixed,'cover_sum':sum(pc.values()),'fauna_named_density_sum':sum(fc.values()),'plant_profile':pc,'fauna_profile':fc,'plant_richness':len(pc),'fauna_named_richness':len(fc),'depth':(float(parent['minimumDepthInMeters'])+float(parent['maximumDepthInMeters']))/2,'lat':float(parent['decimalLatitude']),'lon':float(parent['decimalLongitude'])}
        siteprofiles.append({f:r[f] for f in ('region','year','site','transect','cover_samples','fauna_samples','joint_child_events','plant_richness','fauna_named_richness')})
        if len(plants)>=12 and len(fauna)>=3 and pc and fc:records.append(r)
    a['eligible_transects']=len(records)
    # Observed relative abundance profiles; taxa not detected in the samples
    # are zero entries in the profile, not a claim of biological absence.
    by=C.defaultdict(list)
    for r in records:by[(r['region'],r['site'],r['transect'])].append(r)
    paired=[];timeaudit=[]
    for k,v in by.items():
        for r,s in zip(sorted(v,key=lambda r:r['year']),sorted(v,key=lambda r:r['year'])[1:]):
            d0=D.date.fromisoformat(r['date']);d1=D.date.fromisoformat(s['date'])
            diff=abs((D.date(2000,d0.month,d0.day)-D.date(2000,d1.month,d1.day)).days);diff=min(diff,366-diff)
            dist=111320*math.hypot(r['lat']-s['lat'],(r['lon']-s['lon'])*math.cos(math.radians((r['lat']+s['lat'])/2)))
            audit={'key':k,'year':[r['year'],s['year']],'season_days':diff,'distance_m':dist,'sample_counts':[[r['cover_samples'],r['fauna_samples']],[s['cover_samples'],s['fauna_samples']]]}
            timeaudit.append(audit)
            if s['year']-r['year']!=1 or diff>45 or dist>10 or r['cover_samples']!=s['cover_samples'] or r['fauna_samples']!=s['fauna_samples']:continue
            paired.append(audit|{'plant_bc':bc(relative(r['plant_profile']),relative(s['plant_profile'])),'fauna_bc':bc(relative(r['fauna_profile']),relative(s['fauna_profile'])),'cover_sum_difference_pp':s['cover_sum']-r['cover_sum'],'fauna_named_density_ratio':s['fauna_named_density_sum']/r['fauna_named_density_sum']})
    # Same site-date transect-pairs; no pseudoreplication as independent tests.
    groups=C.defaultdict(list)
    for r in records:groups[(r['region'],r['site'],r['date'])].append(r)
    space=[]
    for k,v in groups.items():
        for r,s in itertools.combinations(v,2):
            if r['cover_samples']!=s['cover_samples'] or r['fauna_samples']!=s['fauna_samples']:continue
            space.append({'key':k,'transects':[r['transect'],s['transect']],'plant_bc':bc(relative(r['plant_profile']),relative(s['plant_profile'])),'fauna_bc':bc(relative(r['fauna_profile']),relative(s['fauna_profile'])),'abs_cover_diff':abs(r['cover_sum']-s['cover_sum']),'abs_depth_diff':abs(r['depth']-s['depth'])})
    return {'source_sha256':HASH,'audit':dict(a),'all_parent_support':siteprofiles,'temporal_pair_audit':timeaudit,'temporal_pairs':paired,'same_site_date_transect_pairs':space,'matched_cover_depth_pairs':[r for r in space if r['abs_cover_diff']<=10 and r['abs_depth_diff']<=.5],'limits':['No spatial or temporal causal inference; optional epifauna sampling limits support. Cover and fauna aggregated at shared parent transect, never as identical quadrats. Named seagrass cover sum (overlapping layers may exceed 100) and species-only epifauna per gram, not ecosystem function or area-wide abundance. Equal observed effort, named species profiles only; unrecorded taxa are zero contributions to recorded profile, not true absences. Site-date and transect-pairs dependent. Permanent marking not verified; temporal eligibility uses ID plus <=10 m and <=45 calendar-day seasonal match. No claim of sampling all species.']}
if __name__=='__main__':
    r=run(get());(O/'results.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
    print('MARINEGEO_JSON '+json.dumps(r,allow_nan=False),flush=True)
