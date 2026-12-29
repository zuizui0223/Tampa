"""Use original authorized Dryad CSV files as inputs after download. No login data needed."""
from pathlib import Path
import hashlib,sys,json,pandas as pd
base=Path(sys.argv[1])
digests={'site_data.csv':'053bd861d5d69037b9121ab3b359510e48c8fd2e9dc8bbc12a7f7562e9202c31',
'species_matrix.csv':'10f1ac2f96d70d249f1950c97da679b1447ded34cede424cb5dce1a1d60b1c9f',
'trait_matrix.csv':'e3c5fb5085619a6f4d73d7973327a777f582368334171fdb7f8d37752cd0fc7a'}
def verified(name):
    p=base/name
    if hashlib.sha256(p.read_bytes()).hexdigest()!=digests[name]:raise ValueError('Recheck source version: '+name)
    return pd.read_csv(p,encoding='latin1',index_col=0)
sites,mat,traits=map(verified,digests)
assert len(sites)==len(mat)==42 and sites.index.is_unique and set(mat.index)==set(sites.index)
assert mat.columns.is_unique and traits.index.is_unique and set(mat.columns)==set(traits.index)
def names(x):
    return [' '.join([v.split('.')[0],v.strip('.').split('.')[-1]]) for v in x]
mat.columns=names(mat.columns)
traits.index=names(traits.index)
assert mat.columns.is_unique
old=pd.read_csv('data/352/zen_sites.csv',index_col=0).drop(columns='coast')
pd.testing.assert_frame_equal(old,mat.loc[old.index,old.columns],check_names=False,check_dtype=False)
genera=set('Accedomoera Allorchestes Ampelisca Amphilochus Ampithoe Aora Aoroides Apherusa Apolochus Bemlos Calliopius Caprella Corophium Crassicorophium Cymadusa Dexamine Dulichiella Echinogammarus Elasmopus Eogammarus Ericthonius Gammaropsis Gammarus Grandidierella Ischyrocerus Lembos Leptocheirus Melita Metacaprella Microdeutopus Microprotopus Monocorophium Paracaprella Paradexamine Parallorchestes Photis Phtisica Pleustes Podocerus Pontogeneia Protohyale Sinocorophium Stenothoe Sunamphitoe Unciola'.split())
mat=mat.loc[:,[s for s in mat.columns if s.split()[0] in genera]]
assert mat.notna().all().all() and (mat>=0).all().all()
traits=traits.loc[mat.columns]
env=sites.loc[mat.index,pd.read_csv('data/354/zen.csv',index_col=0).columns].apply(pd.to_numeric)
from runpy import run_path
fun=run_path('analysis/354_environment.py')['assay']
x=pd.DataFrame({'tube354':traits['Living habit'].map({'Free':0,'Tube/burrow dweller':1}),'macroalgae':traits['eats macroalgae']})
out=fun(mat,mat.index.to_series(),sites.loc[mat.index,'Coast'],env,x)
Path('zen42_environment.json').write_text(json.dumps(out,indent=2,allow_nan=False))
