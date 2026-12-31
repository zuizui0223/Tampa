from pathlib import Path
exec(Path('analysis/biotic476.py').read_text().split('def local')[0].replace('R476','R477'))
from itertools import permutations
q=f.dropna(subset=['feeding']).copy()
q['relative']=q.feeding/q.taxon.map(trait.best_dry_mg)
q['length']=q.taxon.map(trait.length_mm)
q['mass']=q.taxon.map(trait.best_dry_mg)
q['hu']=q.H.groupby(q.id).transform('mean')
def test(z,tag):
 names=sorted(z.taxon.unique())
 slopes=[]
 for name in names:
  t=z[z.taxon==name]
  def center(x):
   a=pd.DataFrame(x,index=t.index)
   return (a-a.groupby([t.site,t.date]).transform('mean')).values
  env=std(center(t[['epi','macro','pred','blade','density','upper']]))
  h=std(center(t['H' if tag=='own' else 'hu']))
  prod=std(center(h*env[:,:4]))
  X=np.column_stack([env,h,prod])
  Y=center(t[['seen','logN']])
  slopes.append(np.linalg.lstsq(X,Y,rcond=1e-8)[0][7])
 S=np.array(slopes)
 traits=z.groupby('taxon')[['feeding','relative','mass','length']].first().loc[names].values
 def score(v,s):
  a=std(v)@s/len(v)
  null=np.array(list(permutations(std(v))))@s/len(v)
  return [a.round(6).tolist(),(abs(null)>=abs(a)-1e-10).mean(0).round(5).tolist()]
 emit(tag,names,S.round(6).tolist(),[score(v,S) for v in traits.T], [score(np.delete(traits[:,0],i),np.delete(S,i,axis=0))[0] for i in range(len(names))])
test(q,'all')
test(q,'own')
test(q[q.region=='BB'],'BB')
test(q[q.region!='BB'],'outsideBB')
test(q[q.groupby(['taxon','region']).seen.transform('max')>0],'occupied')
test(q[q['pred']==0],'noShrimp')
test(q.dropna(subset=['share']),'positivePool')
# Interactions conditional on both geometric area by resource terms
def within(t,tag):
 def center(x):
  a=pd.DataFrame(x,index=t.index)
  return (a-a.groupby([t.site,t.date,t.taxon]).transform('mean')).values
 X=std(center(t[['H','blade','epi','macro','density','upper','pred']]))
 Z=std(center(np.column_stack([X[:,j]*X[:,k] for j in [0,1] for k in [2,3]])))
 D=np.column_stack([X,Z])
 Y=center(t[['seen','logN','share']])
 def fit(mask):return np.linalg.lstsq(D[mask],Y[mask],rcond=1e-8)[0][-4:]
 full=fit(np.ones(len(t),bool))
 loo=np.stack([fit(t.site!=k) for k in t.site.unique()])
 lor=np.stack([fit(t.region!=k) for k in sorted(t.region.unique())])
 emit(tag,'partial',*[v.round(6).tolist() for v in [full,loo.min(0),loo.max(0),lor]])
z=f.dropna(subset=['share']).copy()
within(z,'all6')
within(z[z.groupby(['taxon','region']).seen.transform('max')>0],'observed6')
within(z[z.pred==0],'noshrimp6')
within(z.assign(macro=np.log1p(z.m)),'log1p6')
within(z.assign(macro=(z.m>0).astype(float)),'binary6')
for sp in sorted(z.taxon.unique()):within(z[z.taxon!=sp],sp)
