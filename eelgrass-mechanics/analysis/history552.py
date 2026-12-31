exec(open('analysis/history535.py').read().split("emit('km'")[0].replace('R535','R552'))
t0=pd.read_csv('sarg550.csv')
t0=t0[t0['Substratum categ']=='Seaweed']
emit('sea',len(t0),t0[['Station','Sample ID']].drop_duplicates().shape[0],t0.Taxa.unique().tolist(),list(set(sp)&set(t0.Taxa)))
emit('taxa',t0.groupby('Taxa')['Rafting spec [#]'].sum().to_dict())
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

end=e[[j+'1' for j in sp]].sum().values
obs=np.log1p(np.sum((A[:,f]==0)*end[:,f],1)/e.size())
ctrl=a.loc[Y.index].copy()
emit('balancedN',int(e.size().sum()),ctrl.Region1.nunique())
ctrl['prior']=e.mean0.mean()
ctrl['mid']=new
ctrl['current']=obs
ctrl['change']=Y
rng=np.random.default_rng(552)
for drop in [[],['BB.C'],['OR.A'],['BB.C','OR.A']]:
 b=ctrl.drop(drop)
 X=pd.get_dummies(b.Region1,dtype=float).values
 M=np.eye(len(X))-X@np.linalg.pinv(X)
 ix=[np.where(b.Region1==r)[0] for r in b.Region1.unique()]
 for var in ['mid','current']:
  for scale in ['count','presence']:
   V=b[var].values if scale=='count' else (b[var].values>0).astype(float)
   vv=np.tile(V,(5000,1))
   for ids in ix:vv[1:,ids]=rng.permuted(vv[1:,ids],axis=1)
   v=vv@M;y=M@b.change.values
   z=v@y/np.maximum(np.linalg.norm(v,axis=1)*np.linalg.norm(y),1e-8)
   emit('balanced',drop,var,scale,len(b),int((V>0).sum()),z[0],float(np.mean(abs(z)>=abs(z[0])-1e-10)))
