exec(open('analysis/history535.py').read().split("emit('km'")[0].replace('R535','R548'))
b=pd.read_csv('drift544.csv',parse_dates=['time']).dropna()
for start,end in [('2019-07-01','2021-05-01'),('1979-01-01','2025-01-01')]:
 q=b[(b.time>=start)&(b.time<end)]
 emit('drifters',start,len(q),q.id.nunique())
 for r in sorted(set(reg)):
  yy,xx=coords[a.Region1==r].mean()
  km=np.hypot((q.lat-yy)*111,(q.lon-xx)*111*np.cos(np.radians(yy)))
  emit('near',start,r,float(km.min()),*[int((km<=k).sum()) for k in [25,50,100,200]],q[km<=100].id.nunique())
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
for i,row in coords.iterrows():pass
