"""Increment beyond day of year, same holdouts and penalty as primary."""
from pathlib import Path
exec(Path('analysis/367_field.py').read_text().split('options={')[0])
import json
src=Path('analysis/367_field.py').read_text()
exec('from scipy.special'+src.split('from scipy.special')[1].split('def cv(')[0])
a['doy']=pd.to_datetime(a.date).dt.dayofyear
r={}
for axis in ['year','site']:
 for y in ['clingSeen','clingShare']:
  f=a.dropna(subset=[y]).copy()
  if axis=='year':f=f[f.groupby('site').year.transform('nunique')>=2]
  X=np.column_stack([pd.get_dummies(f['site' if axis=='year' else 'region'],dtype=float).values,f[['L','b','d','epiphytes','m','pred','upper','doy']].values])
  designs={'date':X,'year_and_date':np.column_stack([X,f.year])}
  for j in ['pre','day','post']:
   hs=np.log(f[j+'hs']);p=np.log(f[j+'dpd'])
   designs[j]=np.column_stack([X,hs,p])
   designs[j+'year']=np.column_stack([X,f.year,hs,p])
   designs[j+'H']=np.column_stack([X,hs])
   designs[j+'P']=np.column_stack([X,p])
  obs=f[y].values
  scores=pd.DataFrame(index=f.index)
  for k,M in designs.items():
   v=np.zeros(len(obs))
   for h in f[axis].unique():
    test=f[axis].values==h
    v[test]=predict(M,obs,~test,test,5)
   scores[k]=(v-obs)**2
  b=scores.groupby(f.site).mean()
  delta=b.date-b.pre
  r[axis+y]=dict(mse=b.mean().to_dict(),n=len(b),better=int(sum(delta>0)),gain_by_region=delta.groupby(delta.index.str[:2]).mean().to_dict(),drop_region={g:float(delta[delta.index.str[:2]!=g].mean()) for g in sorted(f.region.unique())})
print('TIMING367',json.dumps(r))
Path('timing367.json').write_text(json.dumps(r,indent=2)+'\n')
