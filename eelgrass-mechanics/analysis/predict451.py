from seasons439 import *
def wave():
 A=np.full((178,168,6),np.nan);ids=[]
 for p in sorted(Path().glob('field448_*.npz')):
  x=np.load(p);ii=x['ids'];ids.extend(ii)
  assert list(x['labels'])==list(m.aa.id.iloc[ii])
  A[ii]=x['A'][:,:,:6]
 assert sorted(ids)==list(range(178))
 return A
def feats(A,u):
 ok=np.isfinite(A);n=ok.sum(1)
 mm=m.length.loc[m.species].to_numpy()
 high=A>(.05*mm**2*u**2)
 # Low load spells after a high hour. Gaps reset history.
 recover=np.zeros_like(n);cur=np.zeros_like(n);past=np.zeros_like(n,bool)
 for j in range(168):
  past=(past|high[:,j])&ok[:,j]
  cur=np.where(past&~high[:,j],cur+1,0)
  recover=np.maximum(recover,cur)
 return dict(peak=np.log(np.nanmax(A,axis=1)),hours=np.log1p(high.sum(1)),rest=np.log1p(recover),cycles=np.log1p((high*3600/m.period[:,:,None]).sum(1)))
def score(A,tag,outid,threshold=.03,axis='region',subset=None):
 features=feats(A,threshold)
 models={'base':[],'peak':['peak'],'hours':['hours'],'rest':['rest'],'cycles':['cycles'],'time':['hours','rest'],'full':['peak','hours','rest']}
 f=m.f.copy()
 if subset is not None:f=f[f.jj.isin(subset)]
 for yname in ['seen','share']:
  z=f.dropna(subset=[yname]).copy()
  y=z[yname].to_numpy()
  i=z.jj.to_numpy();s=pd.Index(m.species).get_indexer(z.taxon)
  assert min(s)>=0
  cat=pd.get_dummies(z.taxon,dtype=float)
  base=np.column_stack([cat,np.log(z[['d','prehs','predpd']]),np.log1p(1000*z[['epiphytes','m']]),z.pred,z.tide.eq('U'),np.log1p(z.area),np.isfinite(A[i,:,0]).sum(1)]).astype(float)
  assert np.isfinite(base).all()
  for name,cols in models.items():
   X=np.column_stack([base]+[features[c][i,s] for c in cols])
   assert np.isfinite(X).all()
   pred=np.empty(len(z))
   for key in z[axis].unique():
    test=z[axis].eq(key).to_numpy()
    pred[test]=m.predict(X,y,~test,test,5)
   z[name]=pred
  z['tag']=tag;z['split']=axis;z['outcome']=yname;z['observed']=y;z['speed']=threshold
  outid.append(z[['tag','speed','split','outcome','region','site','id','taxon','observed',*models]])
  for k in ['all',*sorted(z.region.unique())]:
   t=z if k=='all' else z[z.region==k]
   loss=(t[list(models)].sub(t.observed,axis=0)**2).mean()
   print('P'+sys.argv[2],json.dumps([tag,threshold,axis,yname,k,len(t),loss['base'],(100*(1-loss/loss['base'])).round(5).tolist()]))
if __name__=='__main__':
 A=wave();n=np.isfinite(A[:,:,0]).sum(1)
 print('N451',json.dumps([m.species,len(m.f),int(m.valid.sum()),int(n.sum()),int(n.min()),int(m.f.share.isna().sum()),m.f.groupby('taxon').seen.sum().to_dict(),m.aa.groupby('region').date.unique().apply(list).to_dict()]))
 assert n.min()>0
 rows=[]
 for u in [.02,.03,.05]:
  for axis in ['region','site']:score(A,'wave',rows,u,axis)
 pd.concat(rows).to_csv('scores451.csv',index=False)
