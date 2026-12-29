from pathlib import Path
import pandas as pd, zipfile, hashlib
for p,digest in [('b146','8785f8ac6a2fce9715678277d2a0c84e5cb8d4ac02364dc3f36a9e9d1e18e88a'),('b7d6','d54938eed357e27ebd456dfd7d50c0506e60e8345b524809711b91f8c0cee29e')]:
    assert hashlib.sha256(Path(p+'.zip').read_bytes()).hexdigest()==digest
def read(p,f):
    return pd.read_csv(zipfile.ZipFile(p+'.zip').open(f+'.txt'),sep='\t')
e=read('b146','event').set_index('eventID')
med=pd.read_csv('data/353/axiom.csv',index_col=0)
depth=e.loc[med.index,'minimumDepthInMeters']
assert (depth==e.loc[med.index,'maximumDepthInMeters']).all()
depth.to_csv('data/354/depth.csv')
g=read('b7d6','event')
f=read('b7d6','extendedmeasurementorfact')
f=f[f.measurementType.isin(['shootDensity','shootLength'])].merge(g,left_on='id',right_on='eventID',validate='many_to_one')
# Sum species densities at each quadrat, then average. Shoot lengths are means over sampled taxa.
M={}
for t,fn in [('shootDensity','sum'),('shootLength','mean')]:
    v=f[f.measurementType==t].groupby(['parentEventID','eventID']).measurementValue.agg(fn)
    M[t]=v.groupby(level=0).mean()
    M[t+'N']=v.groupby(level=0).size()
us=pd.read_csv('data/353/marinegeo.csv')
pd.DataFrame(M).loc[us.transect.unique()].to_csv('data/354/structure.csv')
