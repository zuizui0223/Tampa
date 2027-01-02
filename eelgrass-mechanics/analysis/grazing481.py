from pathlib import Path
exec(Path('analysis/biotic476.py').read_text().split('def local')[0].replace('R476','R481'))
f['five']=f.num*f.feeding.notna()
f['weighted']=f.num*f.feeding
f['pod']=f.num-f.five
f['withoutAL']=f.weighted*(f.taxon!='Ampithoe lacertosa')
cols=['num','five','weighted','pod','withoutAL']
z=f.groupby('id').agg({**{c:'sum' for c in cols},**{c:'first' for c in ['site','date','region','epi','density','upper','macro','blade','pred']},'H':'mean'})
for metric in ['weighted','num','five','withoutAL']:
 for tag in ['all','drop2','drop3','rank','trim','tide','extra','altH']:
  t=z.copy()
  if tag=='altH':t['H']=f.assign(r=np.exp(f.H)).groupby('id').r.mean()
  def center(x):
   a=pd.DataFrame(x,index=t.index)
   return (a-a.groupby([t.site,t.date]+([t.upper] if tag=='tide' else [])).transform('mean')).values
  def design():
   X=std(center(t[['density','H','blade','macro','pred','upper']]))
   N=std(center(np.log1p(t[metric])))
   if tag=='trim':
    X=np.clip(X,-2,2);N=np.clip(N,-2,2)
   Z=std(center(N*X[:,:3]))
   if tag=='rank':Z=std(center(pd.DataFrame(Z,index=t.index).rank()))
   D=np.column_stack([X,N,Z[:,0],Z[:,2]])
   if tag=='extra':D=np.column_stack([D,std(center(np.column_stack([N[:,0]**2,X[:,1]**2,N[:,0]*X[:,3],N[:,0]*X[:,5]])))])
   return np.column_stack([D,Z[:,1]]),std(center(t.epi)).ravel()
  D,Y=design()
  weight=t.assign(w=D[:,-1]**2).groupby('site').w.sum().sort_values(ascending=False)/len(t)
  if tag.startswith('drop'):
   t=t[~t.site.isin(weight.index[:int(tag[-1])])]
   D,Y=design()
  def fit(m):return np.linalg.lstsq(D[m],Y[m],rcond=1e-8)[0][-1]
  full=fit(t.pred>=0)
  loo=[fit(t.site!=k) for k in t.site.unique()]
  reg=[fit(t.region!=k) for k in sorted(t.region.unique())]
  A=D[:,:-1]
  residual=Y-A@np.linalg.lstsq(A,Y,rcond=1e-8)[0]
  v=D[:,-1]-A@np.linalg.lstsq(A,D[:,-1],rcond=1e-8)[0]
  sc=pd.Series(v*residual,index=t.index).groupby(t.site).sum().values
  signs=np.random.default_rng(481).choice([-1,1],size=(19999,len(sc)))
  p=(1+(abs(signs@sc)>=abs(sc.sum())-1e-10).sum())/20000
  emit(metric,tag,len(t),full,min(loo),max(loo),reg,p,weight.iloc[:3].to_dict())
