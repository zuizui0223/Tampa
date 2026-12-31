import json,pandas as pd,numpy as np,io
from pathlib import Path
def emit(*x):print('R512',json.dumps(x,allow_nan=False))
d=pd.read_excel('data508/877809',sheet_name=0)
d.columns='meadow time co2 nutrients treatment tank rep detritus ulva recruit area leaves bites ncp cr flowering'.split()

from scipy.stats import spearmanr,binomtest
from itertools import product,permutations
d['wk']=d.time.map({'Initial':0,'week 1':1,'week 2':2,'week 3':3,'week 4':4,'week 6':6})
assert not d.duplicated(['meadow','treatment','tank','wk']).any()
def wide(m,x):
 return d[d.meadow==m].pivot(index=['treatment','tank'],columns='wk',values=x).values
def sign(k,x):
 x=x[np.abs(x)>1e-8]
 emit('paired',k,int(len(x)),float(np.mean(x>0)),float(binomtest((x>0).sum(),len(x)).pvalue))
for m in ['High','Low']:
 u,b,a=[wide(m,x) for x in ['ulva','bites','area']]
 for k,x in zip(['ulva','bites','area'],[u,b,a]):
  emit('time',m,k,np.round(x.mean(0),5).tolist()[int(k=='bites'):],np.round(x.std(0,ddof=1)/np.sqrt(8),5).tolist()[int(k=='bites'):])
 sign(m+'bites',b[:,-1]-b[:,1])
 sign(m+'area',a[:,-1]-a[:,0])
 emit('loss',m,float(a[:,-1].mean()/a[:,0].mean()-1))
 if m=='High':
  perms=np.array(list(permutations(range(8))))
  def exact(k,x,y):
   X=x-x.mean();Y=y-y.mean()
   den=np.linalg.norm(X)*np.linalg.norm(Y)
   r=X@Y/den
   t=x[::2]-x[1::2];q=y[::2]-y[1::2]
   Z=np.array(list(product([-1,1],repeat=4)))
   emit('lag',k,float(r),float(np.mean(abs(Y[perms]@X/den)>=abs(r)-1e-10)),float(spearmanr(x,y).statistic),float((t@q)/max(1e-12,t@t)),float(np.mean(abs(Z@(t*q))>=abs(t@q)-1e-10)))
  for i in [3,4]:
   exact('stock_to_next_bites_'+str(i),u[:,i],b[:,i+1])
   exact('stock_to_change_'+str(i),u[:,i],b[:,i+1]-b[:,i])
   exact('loss_to_next_bites_'+str(i),u[:,i-1]-u[:,i],b[:,i+1])
   exact('bites_to_next_ulva_'+str(i),b[:,i],u[:,i+1])
   exact('bites_to_next_area_'+str(i),b[:,i],np.log((.01+a[:,i+1])/(.01+a[:,i])))
  exact('bite3_to_area4raw',b[:,3],a[:,4]/a[:,3]-1)
  exact('bite4_to_area6raw',b[:,4],a[:,5]/a[:,4]-1)
  emit('early',int((b[:,3]>0).sum()),int((b[:,4]>0).sum()),float(u[:,3].min()),float(u[:,4].min()))
  emit('matrix',np.stack([u[:,1:],b[:,1:],a[:,1:]],axis=1).round(6).tolist())

def rd(n):
 return pd.read_csv(io.StringIO(Path('data508/'+str(n)).read_text().split('*/')[-1].strip()),sep='\t')

f=rd(930967)

for l in [f]:
 l['sum']=l.iloc[:,12:20].sum(1)
 l['occ']=(l.iloc[:,12:20]>0).sum(1)
def panels(df,col):return df.assign(Plot=df.Plot.str.extract(r'(\d+)')[0].astype(int)).pivot(index='Plot',columns='Period',values=col)
c=panels(f,'sum')
m=panels(rd(931119),'Shoot den [#/m**2]')
assert c.index.equals(m.index)
emit('cont',c.groupby([(c.T1>0).astype(int),(c.T2>0).astype(int)]).size().to_list())
f['Plot']=f.Plot.str.replace(r'^P0*','P',regex=True)
x=f[f.Period=='T1'].assign(Plot=lambda z:z.Plot.str[1:].astype(int)).set_index('Plot').loc[c.index]
treatment=pd.get_dummies(x.Treat,dtype=float).values
for name,idx in [('all',range(12,20)),('no_ph',list(range(12,18))+[19]),('gammarus',range(14,18))]:
 f['sub']=f.iloc[:,list(idx)].sum(1)
 cnt=panels(f,'sub')
 past=np.log1p(cnt.T1);recent=np.log1p(cnt.T2)
 again=((cnt.T1>0)&(cnt.T2>0)).astype(float)
 for label,y,base in [('early',m.T2,m['T0']),('late',m.T3,m.T2)]:
  X=np.column_stack([treatment,np.log1p(base),past,recent,again])
  z=np.log1p(y).values
  def fit(i):return np.linalg.lstsq(X[i],z[i],rcond=None)[0][-1]
  vals=[fit(np.arange(len(X))!=j) for j in range(len(X))]
  emit('quebec',name,label,int(again.sum()),int(np.linalg.matrix_rank(X)),X.shape[1],fit(np.ones(len(X),bool)),min(vals),max(vals))
