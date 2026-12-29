from pathlib import Path
import pandas as pd,zipfile,hashlib
assert hashlib.sha256(Path('b7d6.zip').read_bytes()).hexdigest()=='d54938eed357e27ebd456dfd7d50c0506e60e8345b524809711b91f8c0cee29e'
z=zipfile.ZipFile('b7d6.zip')
def read(s):return pd.read_csv(z.open(s+'.txt'),sep='\t')
m=read('occurrence')
a=read('extendedmeasurementorfact')
a=a[a.measurementType=='percentCover'].merge(m,on='occurrenceID',validate='1:1')
a=a[a.scientificName.isin(['Acanthophora spicifera','Caulerpa sertularioides','Ulothrix speciosa','Chlorophyta','Dictyota','Halimeda','Phaeophyceae'])]
a['transect']=a.id_x.str.rsplit(':',n=1).str[0]
c=a.groupby(['transect','scientificName']).measurementValue.mean().unstack()
c['sum_recorded_cover']=c.sum(1)
c.to_csv('data/357/cover.csv')
print(c[c.index.str.contains('USA')].to_string())
import io,urllib.request
def tab(i):
    f=Path(str(i)+'.tab')
    if not f.exists():
        f.write_bytes(urllib.request.urlopen(f'https://doi.pangaea.de/10.1594/PANGAEA.{i}?format=textfile',timeout=60).read())
    return pd.read_csv(io.StringIO(f.read_text().split('*/\n')[1]),sep='\t')
s,t,a,w=map(tab,[992557,992558,992559,942686])
assert s.groupby('Event')['Species UID'].nunique().eq(3).all() and not s.duplicated(['Event','Species UID']).any()
u=a[['Event','Station','DOE [day]',a.columns[7],a.columns[8],a.columns[10]]].copy()
u.columns=['event','plot','days','cage','nutrient','algae_dw_g_m2']
u['shoots_m2']=u.event.map(s.groupby('Event')['Shoot den [#/m**2]'].sum())
u['amphipods_m2']=u.event.map(t.set_index('Event')['Amphipoda [#/m**2]'])
assert len(u)==24 and u.days.eq(63).all() and u.notna().all().all()
u.to_csv('data/357/changuu.csv',index=False)
w['shoots_m2']=w.iloc[:,4]+w.iloc[:,5]
w[['Site','Exp treat','Block','shoots_m2','Macroalgae cov [%]']].to_csv('data/357/chwaka.csv',index=False)
