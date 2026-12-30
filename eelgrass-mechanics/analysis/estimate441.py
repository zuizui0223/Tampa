from seasons439 import *
allrows=[]
files=sorted(Path().glob('season439_*.json'))
assert len(files)==32
for p in files:allrows+=json.load(open(p))
assert sorted(map(tuple,[r[:4] for r in allrows]))==sorted(t for i in range(178) for t in draw(i))
names=['BB','OR','SD','WA']
def emit(k,v):print('R441',json.dumps([k,v],default=lambda x:x.tolist(),allow_nan=False))
yearly=[];weekly=[]
for i in range(178):
 w=ocean(station(i));mask=np.isfinite(w[:,0]);r=m.aa.iloc[i]
 for y in range(2019,2025):
  a=(years==y)
  yearly.append([i,r.region,r.site,station(i),y,int((mask&a).sum()),int(a.sum())])
# Verify represented hours including sparse strata, retain gaps.
df=pd.DataFrame([r[:8] for r in allrows],columns='i h b n region station code candidate'.split())
assert df.n.sum()==sum(r[5] for r in yearly)
df['year']=years[df.h];df['season']=season[df.h]
df['event']=df.n*(df.code==1);df['unknown']=df.n*(df.code<0)
df['initial']=df.n*df.candidate
df['site']=m.aa.site.to_numpy()[df.i]
df.to_csv('annual441_draws.csv',index=False)
coverage=pd.DataFrame(yearly,columns='i region site station year valid possible'.split())
coverage.to_csv('annual441_coverage.csv',index=False)
def stats(t):
 return [len(t),int(t.n.sum()),int(t.candidate.sum()),int((t.code==1).sum()),int((t.code<0).sum()),int(t.event.sum()),int(t.unknown.sum()),int(t.initial.sum()),int(t[t.code==1].i.nunique()),int(t[t.code==1].site.nunique())]
emit('total',stats(df))
emit('region',[[r,stats(df[df.region==r])] for r in names])
emit('season',[[int(q),stats(t)] for q,t in df.groupby('season')])
emit('year',[[int(q),stats(t)] for q,t in df.groupby('year')])
emit('strata',[[int(q),stats(t)] for q,t in df.groupby('b')])
emit('quality',[[int(q),int((df.code==q).sum())] for q in [-2,-1,0,1]])
emit('regyear',[[str(r),int(y),int(t.valid.sum()),int(t.possible.sum()),stats(df[(df.year==y)&(df.region==r)])] for (r,y),t in coverage.groupby(['region','year'])])
emit('regseason',[[str(r),int(q),stats(t)] for (r,q),t in df.groupby(['region','season'])])
emit('station',[[int(s),int(t.i.nunique())] for s,t in coverage.groupby('station')])
emit('species',[[s,sum(r[3]*r[8+j] for r in allrows if r[6]==1),sum(r[8+j] for r in allrows if r[6]==1)] for j,s in enumerate(m.species)])
events=[r for r in allrows if r[6]==1]
emit('eventSamples',[r[:6]+r[8:14] for r in events])
for q in range(4):
 t=df[df.season==q]
 emit('lambda'+str(q),np.quantile([v[4]*v[5]/(2*np.pi*v[0]) for v in (forcing(i,h) for i,h in zip(t.i,t.h))],[0,.5,.9,.99,1]))
