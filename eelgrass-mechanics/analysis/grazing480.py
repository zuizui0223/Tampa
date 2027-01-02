from pathlib import Path
exec(Path('analysis/biotic476.py').read_text().split('def local')[0].replace('R476','R480'))
f['five']=f.num*f.feeding.notna()
f['weighted']=f.num*f.feeding
f['pod']=f.num-f.five
f['withoutAL']=f.weighted*(f.taxon!='Ampithoe lacertosa')
cols=['num','five','weighted','pod','withoutAL']
z=f.groupby('id').agg({**{c:'sum' for c in cols},**{c:'first' for c in ['site','date','region','epi','density','upper','macro','blade','pred']},'H':'mean'})
for metric in cols:
 for subset in ['all','SD','outsideSD','noShrimp']:
  t=z[{'all':z.pred>=0,'SD':z.region=='SD','outsideSD':z.region!='SD','noShrimp':z.pred==0}[subset]].copy()
  if not t[metric].sum():continue
  def center(x):
   a=pd.DataFrame(x,index=t.index)
   return (a-a.groupby([t.site,t.date]).transform('mean')).values
  X=std(center(t[['density','H','blade','macro','pred','upper']]))
  N=std(center(np.log1p(t[metric])))
  D=np.column_stack([X,N,std(center(N*X[:,:3]))])
  Y=std(center(t.epi)).ravel()
  def fit(mask):return np.linalg.lstsq(D[mask],Y[mask],rcond=1e-8)[0][-4:]
  b=fit(t.pred>=0)
  loo=np.stack([fit(t.site!=k) for k in t.site.unique()])
  emit(metric,subset,len(t),*[v.round(5).tolist() for v in [b,loo.min(0),loo.max(0)]])
