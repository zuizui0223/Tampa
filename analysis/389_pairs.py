import csv,json,sys
from statistics import mean
d={(r['key'],float(r['U'])):r for r in csv.DictReader(open(sys.argv[1])) if r['mode']=='slow' and float(r['T'])==2}
for u in [.101,.154,.206]:
 pairs=[(r,d[k,u]) for (k,v),r in d.items() if v==.05 and (k,u) in d]
 plants={r['plant'] for r,s in pairs}
 for sp in ['pen','cal']:
  def metric(t,name):
   return float(t[sp+'hit'])*(float(t['total_ml']) if name=='volume' else 1.)
  for name in ['share','volume']:
   p=[[mean(metric(t[i],name) for t in pairs if t[0]['plant']==plant) for i in (0,1)] for plant in sorted(plants)]
   print(json.dumps([u,len(pairs),len(plants),sp,name,*map(mean,zip(*p)),sum(b<a for a,b in p)]))

