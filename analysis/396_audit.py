from pathlib import Path
src=Path('analysis/395_field.py').read_text()
exec(src.split('if True:')[0])
# Verify quadrat missingness before summation. Audit records outside the model too.
species=length.index[~length.index.str.startswith('Caprella ')]
q=pd.read_csv('20230824_allepifauna_wide_macrophyte.csv',encoding='latin1')
data=q[q.transect_unique_code.astype(str).str.startswith('WA.')]
focus=data[data.transect_unique_code.isin(aa[aa.region=='WA'].index)]
for name,df in [('all',data),('model',focus)]:
 print('GEN396',json.dumps([name,df[['Ampithoe sp.','Aoroides sp.','Ischyrocerus sp.','Podocerus sp.']].sum().to_dict()]))
 print('QUAD396',json.dumps([name,len(df),df[species].isna().sum().to_dict(),df[species].sum().to_dict(),[c for c in df if c.split(' ')[0] in {s.split(' ')[0] for s in species} and c not in species and pd.to_numeric(df[c],errors='coerce').sum()>0]]))
# Use the exact v395 out-of-region predictions.
src=Path('analysis/395_field.py').read_text()
exec(src[src.index('if True:'):])
for target in ['seen','share']:
 p=pd.read_csv('pred395_'+target+'.csv')
 for region,t in p.groupby('region'):
  for lab,u in [('all',t),('recorded',t[t.taxon.isin(t.loc[t.observed>0,'taxon'])])]:
   if not len(u):continue
   # Decompose MSE into squared region-by-species bias and centered error
   # with equal site weights (balanced eligible taxa).
   assert u.groupby('id').taxon.nunique().eq(u.taxon.nunique()).all()
   e=u[['raw','fit','fixed','orbital','orbital_load']].sub(u.observed,axis=0)
   mse=e.pow(2).groupby(u.site).mean().mean()
   bias=e.groupby([u.site,u.taxon]).mean().groupby(level=1).mean().pow(2).mean()
   assert (mse-bias>=-1e-10).all()
   print('DEC396',json.dumps([target,region,lab,u.taxon.nunique(),mse.to_dict(),bias.to_dict(),(mse-bias).to_dict()]))
