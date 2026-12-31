import numpy as np,json,matplotlib.pyplot as plt
from pathlib import Path
p=Path(__file__).resolve().parent
d=json.loads((p.parent/'results/switch490.json').read_text())
r=next(t[1] for t in d['489'] if t[0]=='epi')
sites=[s for row in d['489'] if row[0]=='area' for s in row[1]]
colors=['#047d79','#be5233','#445a80']
plt.rcParams.update({'svg.fonttype':'none','font.size':9,'axes.titleweight':'bold','axes.titlesize':10,'axes.spines.top':False,'axes.spines.right':False})
fig,(a,b)=plt.subplots(1,2,figsize=(8.8,4.65))
y=np.arange(15)[::-1]
x=[100*np.expm1(r[s]) for s in sites]
a.axvline(0,color='#86929b',lw=1)
for i,c in enumerate([colors[0]]*7+[colors[2]]*5+[colors[1]]*3):
 a.plot([0,x[i]],[y[i]]*2,c=c,lw=1.5)
 a.scatter(x[i],y[i],c=c,s=24,zorder=2)
a.set_yticks(y,sites);a.set_xlabel('Change in epiphyte load (%)')
a.set_title('a   Grazer access versus deterrent',loc='left')
a.set_xlim(-94,45)
for j in [7.5,2.5]:a.axhline(j,color='#dddddd',ls=':')
b.axvline(0,color='#86929b',lw=1)
for j,k in enumerate(['T1','T2','both']):
 for i,v in enumerate(['growth','chl']):
  u=next(t[3][0] for t in d['490'] if t[:3]==[k,'total',v])
  yy=2-j+.1-.2*i
  b.plot(u[1:],[yy,yy],c=colors[i],lw=1.5)
  b.scatter(u[0],yy,c=colors[i],s=28,label=None if j else ['Leaf elongation','Epiphyte chlorophyll'][i])
b.set_yticks([2,1,0],['Initial','Concurrent','Concurrent\nadjusted for initial'])
b.set_ylim(-.45,3.18);b.legend(frameon=False,loc='upper left')
b.set_title('b   Amphipod counts in Québec',loc='left');b.set_xlabel('Standardized slope at mean initial load')
plt.tight_layout(pad=1.3)
plt.savefig(p/'switch490.svg')
plt.savefig(p/'switch490.png',dpi=120)
