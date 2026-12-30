from pathlib import Path
exec(Path('run375.py' if Path('run375.py').exists() else 'analysis/375_test.py').read_text().split('for m,N in')[0])
from itertools import product
E=z.EI.quantile([.1,.25,.5,.75,.9]).values
width=z.width.median()/1000
thick=z.thickness.median()/1000
rows=pd.DataFrame([[i,u,t,.15,width,thick,ei,1000] for (i,ei),u,t in product(enumerate(E),[.05,.1,.15,.2],[1.1,1.4,2.,3.,4.,5.])],columns=cases.columns)
for m,N in [(5,300),(7,600)]:
 ok,A=calc(rows[cases.columns],m,N)
 rows['valid'+str(m)]=ok
 for j,lab in [(0,'drag'),(2,'combined'),(5,'fourth')]:
  rows[lab+str(m)]=A[:,j].argmin(axis=1)
rows.to_csv('factorial375.csv',index=False)
h=rows[rows.valid5&rows.valid7]
print(len(h),h.groupby('T').drag7.agg(['size','median']))
for k in ['T','U','key']:
 for y in ['drag7','combined7','fourth7']:
  d=h.pivot(index=[i for i in ['T','U','key'] if i!=k],columns=k,values=y)
  delta=(d.iloc[:,-1]-d.iloc[:,0]).dropna()
  print(k,y,len(delta),delta.median(),(delta<0).sum(),(delta>0).sum())
