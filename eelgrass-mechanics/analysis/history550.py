exec(open('analysis/history535.py').read().split("emit('km'")[0].replace('R535','R550'))
import requests,io
r=requests.get('https://doi.pangaea.de/10.1594/PANGAEA.931830?format=textfile',timeout=50)
emit('pan',r.status_code,len(r.content),r.text.split('*/')[-1][:450])
if '*/' in r.text:
 t0=pd.read_csv(io.StringIO(r.text.split('*/')[-1].strip()),sep='\t')
 emit('rows',t0.shape,t0.columns.tolist()[:55],t0.astype(str).apply(lambda x:x.str.contains('amphipod|caprella|ampithoe',case=False)).sum().sum())
 t0.to_csv('sarg550.csv',index=False)
m=p[(p.lag==1)&(p.Year==2020)&p.line.isin(d.line)].set_index('line')
old=d.set_index('line')
for j in np.where(f)[0]:
 for i in np.where((C[:,j]==0)&(D[:,j]>0))[0]:
  m0=m[m.site1==a.index[i]][sp[j]+'1'].dropna()
  emit('middle',a.index[i],sp[j],len(m0),m0.sum(),int(D[i,j]),float(a.mean0.iloc[i]),float(a.mean1.iloc[i]))
k=[j+'1' for j in sp]
m=m.dropna(subset=k);e=old.loc[m.index].copy()
for i,j in enumerate(sp):e['m'+str(i)]=m[j+'1']
e=e.groupby('site1')
B=e[['m'+str(i) for i in range(len(sp))]].sum().values
A=e[[j+'0' for j in sp]].sum().values
Y=e.mean1.mean()-e.mean0.mean()
new=np.log1p(np.sum((A[:,f]==0)*B[:,f],1)/e.size())
emit('ordered',len(new),new[new>0].to_dict(),Y.groupby(new>0).mean().to_dict(),float(Y.corr(new)))

new=new.reindex(a.index)
a['nov']=new
a['end']=np.log1p((D[:,f]*(C[:,f]==0)).sum(1)/a.n)
a['midscar']=Y.reindex(a.index)
for out in ['mean1','midscar']:
 for ctrl in [['mean0','M0','M1','E1'],['mean0','M0','M1','E1','D1','A1','E0']]:
  for v in ['nov','end']:
   b=a.dropna(subset=['nov'])
   emit('orderedFit',out,v,len(ctrl),fit(b,ctrl+[v],y=out,targets=[v]),fit(b.drop('BB.C'),ctrl+[v],y=out,targets=[v]))
for k in ['nov','end']:
 b=a.dropna(subset=['nov'])
 X=pd.get_dummies(b.Region1,dtype=float).values
 e0=b.mean1-b.mean0
 def res(x):return x-X@np.linalg.lstsq(X,x,rcond=None)[0]
 def cor(x):return np.corrcoef(res(x),res(e0))[0,1]
 rng=np.random.default_rng(550)
 v=b[k].values
 ix=[np.where(b.Region1==r)[0] for r in b.Region1.unique()]
 def perm():
  w=v.copy()
  for i in ix:w[i]=rng.permutation(v[i])
  return cor(w)
 emit('test',k,float(cor(v)),(1+sum(abs(perm())>=abs(cor(v))-1e-10 for _ in range(4999)))/5000)
