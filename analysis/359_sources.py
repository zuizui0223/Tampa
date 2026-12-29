from pathlib import Path
import pandas as pd,numpy as np,urllib.request,hashlib,io
out=Path('data/359')
out.mkdir(exist_ok=True,parents=True)
raw='https://raw.githubusercontent.com/keilastark/HMS-Seagrass/423e891e81390104c53d19a83295e0a0661ec321/Data/'
def read(name,digest):
    f=Path('hms')/name
    url=('https://borealisdata.ca/api/access/datafile/' if name.isdigit() else raw)+name
    content=f.read_bytes() if f.exists() else urllib.request.urlopen(url,timeout=90).read()
    assert hashlib.sha256(content).hexdigest()==digest
    return pd.read_csv(io.BytesIO(content))
x=read('151386','5a02a3813799c10a0e64f2d5eaac08e75f4913917ae63ec116e9147c5bf0ac9e').set_index('Name')
y=read('151384','82b0538a3cec5badb206edd1f57a4dcd287d228a6e4172055bbdbe4b307542e0').dropna(how='all')
y=y.set_index(y.columns[0]); y.columns=y.columns.str.replace('.',' ',regex=False)
pi=read('pi.csv','8900d7ffff9549bda1269e9923529a530f8584e93420e5f01f2f526afd0bc27c').set_index('Quadrat')
ep=read('Hakai_2017_Epiphyte_Data.csv','6c7485ae8447cd5ce2f4406bf7a53bc3fff6d68d1001ede76b926417cb6b83df')
assert len(x)==len(y)==len(pi)==102 and set(x.index)==set(y.index)==set(pi.index)
cols=['Ampithoe dalli','Ampithoe lacertosa','Ampithoe valida','Photis brevipes','Caprella californica','Caprella laeviuscula','Caprella natalensis','Orchomenella recondita']
f=pi.join(x[['shoot_density','macroalgae_biomass']],validate='1:1').join(y[cols],validate='1:1')
f.to_csv(out/'bc_quadrats.csv')
ep['Site']=ep.site.map({'inner choked i5':'Choked_Inner','sand spit':'Sandspit','triquet bay':'Triquet_Bay','triquet north':'Triquet_North'})
# Gravimetric proxy from loaded filter less tare. Flag an anomalous >1g difference separately.
ep['net_g']=ep['GF/C with dry sample (g)']-ep['GF/C weight (g)']
print(ep.groupby('Site').net_g.describe())
ep.groupby('Site').net_g.agg(['size','count','median','mean','max']).to_csv(out/'bc_filters.csv')
# St Lawrence study: retain three-way data without inventing an algal covariate
def table(n):
    f=Path(str(n)+'.tab')
    txt=f.read_text() if f.exists() else urllib.request.urlopen(f'https://doi.pangaea.de/10.1594/PANGAEA.{n}?format=textfile',timeout=90).read().decode()
    return pd.read_csv(io.StringIO(txt.split('*/\n')[1]),sep='\t')
a,d,e=map(table,[931116,931119,931118])
a=a[a.Species.str.match('^(Calliopius|Corophium|Gammarus|Pontogeneia) ') & ~a.Species.str.contains('sp\\. ')].copy()

a['count_sum']=a.filter(regex='^Epifauna').sum(axis=1,min_count=1)
a['plotid']=a.Plot.astype(int)
c=a.pivot_table(index=['Period','plotid'],columns='Species',values='count_sum',aggfunc='sum')
chl=table(931114)
frames=[]
for u,field in [(d,d.columns[-1]),(e,e.columns[-1]),(chl,'Chl a [µg/g]')]:
    u=u[u.Period.isin(['T1','T2'])].copy()
    u['plotid']=u.Plot.str[1:].astype(int)
    frames.append(u[u.Period.isin(['T1','T2'])].set_index(['Period','plotid'])[[field]])
j=pd.concat(frames+[c.loc[['T1','T2']]],axis=1).sort_index()
assert j.index.is_unique
j.to_csv(out/'st_lawrence.csv')
print(j.shape,j.count())
