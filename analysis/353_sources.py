"""Rebuild reduced field tables from CC BY 4.0 Darwin Core Archives."""
from pathlib import Path
import hashlib,urllib.request,zipfile,pandas as pd
for file,url,h in [
 ('b146','https://ipt.biodiversity.be/archive.do?r=axiom','8785f8ac6a2fce9715678277d2a0c84e5cb8d4ac02364dc3f36a9e9d1e18e88a'),
 ('b7d6','https://ipt-obis.gbif.us/archive.do?r=marinegeo-seagrass-monitoring','d54938eed357e27ebd456dfd7d50c0506e60e8345b524809711b91f8c0cee29e')]:
    p=Path(file+'.zip')
    if not p.exists():p.write_bytes(urllib.request.urlopen(url,timeout=90).read())
    assert hashlib.sha256(p.read_bytes()).hexdigest()==h,'Check archive version before replacing derived tables'
import zipfile,pandas as pd
def rd(i,t):return pd.read_csv(zipfile.ZipFile(i+'.zip').open(t+'.txt'),sep='\t')
a=rd('b146','occurrence'); e=rd('b146','event');m=rd('b7d6','occurrence');g=rd('b7d6','event');f=rd('b7d6','extendedmeasurementorfact')
u=m.merge(f[f.measurementType=='epifaunaAbundance'],on='occurrenceID').merge(g,on='eventID')
root=Path('data/353')
root.mkdir(exist_ok=True,parents=True)
assert a.individualCount.sum()==10720 and len(u)==1364
v=e[e.samplingProtocol.eq('Airlift')].set_index('eventID')
assert v.sampleSizeValue.eq(.18).all() and v.eventRemarks.eq('Day').all()
a=a[a.taxonRank.isin(['species','subspecies'])].copy()
a['species']=a.genus+' '+a.specificEpithet
assert a.species.notna().all()
print(a.loc[a.scientificName!=a.species,['scientificName','species']].drop_duplicates().head(10))
ax=a.pivot_table(index='eventID',columns='species',values='individualCount',aggfunc='sum',fill_value=0).reindex(v.index,fill_value=0)
ax=ax.loc[:,ax.sum()>0]
ax.insert(0,'site',v.parentEventID.str.split('-').str[:3].str.join('-'))
ax.insert(0,'zone',v.parentEventID.str.split('-').str[:2].str.join('-'))
ax.insert(0,'year',v.eventDate.str[:4])
ax.insert(0,'basin',v.island)
us=u[u.countryCode=='US'].copy()
assert us.habitat.eq('seagrass').all() and us.measurementUnit.eq('number g-1 macrophyte').all()
assert us.occurrenceID.is_unique
a=us[(us.order=='Amphipoda') & (us.taxonRank.str.lower()=='species')]
ev=us.set_index('eventID').groupby(level=0).first()
mg=a.pivot_table(index='eventID',columns='scientificName',values='measurementValue',aggfunc='sum',fill_value=0).reindex(ev.index,fill_value=0)
mg.insert(0,'site',ev.parentEventID.str.split(':').str[2])
mg.insert(0,'transect',ev.parentEventID)
mg.insert(0,'year',ev.eventDate.str[:4])
mg.insert(0,'basin',ev.parentEventID.str.split(':').str[1].str.split('_').str[0])
for key,m in [('axiom',ax),('marinegeo',mg)]:
    print(key,m.shape,m.iloc[:,4:].sum().sum(),m.iloc[:,:4].nunique(),(m.iloc[:,4:].sum(1)>0).sum())
    m.to_csv(root/(key+'.csv'),float_format='%.9g')
