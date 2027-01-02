import json,glob
import pandas as pd
d=pd.read_csv('annual441_draws.csv')
rows=sum([json.load(open(f)) for f in glob.glob('fixed444_*.json')],[])
x=pd.DataFrame(rows,columns=['i','h','n','region','fixed'])
q=d.merge(x,on=['i','h','n','region'],how='left',validate='one_to_one')
assert (q.fixed.isna()==(q.season==2)).all() and len(x)==sum(q.season!=2)
q['fixed']=q.fixed.fillna(q.code).astype(int)
q.to_csv('compare445.csv',index=False)
for (r,a,b),t in q.groupby(['region','code','fixed']):
 print('T445',json.dumps([r,int(a),int(b),len(t),int(t.n.sum())]))
for r,t in q.groupby('region'):
 pairs=[]
 for site in sorted(t.site.unique()):
  u=t[t.site!=site]
  pairs.append([str(site),float(u.event.sum()/u.n.sum()),float(u.n[u.fixed==1].sum()/u.n.sum())])
 print('S445',json.dumps([r,pairs]))
