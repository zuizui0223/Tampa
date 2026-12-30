from pathlib import Path
import matplotlib as mpl, matplotlib.pyplot as plt, numpy as np,json
root=Path(__file__).resolve().parent
path=root/'wave474.json'
if not path.exists():path=root.parent/'results'/path.name
d=json.loads(path.read_text())
ink,sea,red,gold,muted='#183348','#007e79','#c44b33','#c58b20','#687d89'
mpl.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','svg.fonttype':'none','svg.hashsalt':'eel','axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':muted,'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'axes.titleweight':'bold','axes.titlesize':10})
def save(i):
 plt.tight_layout(pad=1.3)
 plt.savefig(root/f'fig{i}.svg',metadata={'Date':None})
 plt.savefig(root/f'fig{i}.png',dpi=120)
 plt.close()
def title(a,t):
 a.set_title(t,loc='left',pad=11)
 a.grid(axis='y',color='#e3ebed',lw=.6);a.set_axisbelow(True)
x=np.arange(6)
def ticks(a):a.set_xticks(x,['M'+str(i) for i in x])
fig,(a,b,c)=plt.subplots(1,3,figsize=(9,3))
title(a,'a   Moving attachment site')
a.set(xlim=(-.1,1.15),ylim=(-.1,1.18));a.axis('off')
t=np.linspace(0,1,100)
a.plot(.14*t*t,t,color=muted,lw=3)
a.plot(.8*t*t,t-.44*t**3,color=sea,lw=4)
a.plot([-.1,1.15],[0,0],color=ink)
a.scatter(.45,.564,color=red,s=70,zorder=5)
for y,start,end,lab,col in [(.76,.47,1,'Water',ink),(.34,.64,.35,'Blade',sea)]:
 a.annotate('',(end,y),(start,y),arrowprops=dict(arrowstyle='->',color=col,lw=1.8))
 a.text(max(start,end)-.14,y+.05,lab,color=col,ha='center')
a.text(.61,.12,'Local drag\nand torque',color=red)
a.text(.23,1,'Stiffer',color=muted)
title(b,'b   Waveform')
b.plot(t,np.sin(2*np.pi*t),color=muted,label='Sine')
b.plot(t,(np.sin(2*np.pi*t)-.2*np.cos(4*np.pi*t))/np.sqrt(1.04),color=red,label='Skewed')
b.set(xlabel='Time / period',ylabel='Velocity / U',ylim=(-1.25,1.8));b.legend(frameon=False,ncol=2,fontsize=8)
title(c,'c   Vertical profile')
c.plot(t*0+1,t,color=muted,label='Uniform')
c.plot(.8+.4*t,t,color=sea,label='Sheared')
c.set(xlabel='Velocity multiplier',ylabel='Height / blade length',ylim=(0,1.28));c.legend(frameon=False,ncol=2,fontsize=8)
save(1)
fig,axs=plt.subplots(2,2,figsize=(8,5))
for a,j,l in zip(axs.flat,[0,1,2,3],['a   Tip travel (mm)','b   Tip phase (degrees)','c   Horizontal drag proxy (mN)','d   Meadow height (mm)']):
 title(a,l);ticks(a)
 y=[z['mae'][j] if j<3 else z['meadow'][0][1] for z in d]
 a.bar(x,y,width=.64,color=[muted]+[sea]*4+[ink])
 a.set_ylabel('Mean absolute error');a.set_ylim(0,max(y)*1.25)
 for i,v in enumerate(y):a.text(i,v+.025*max(y),f'{v:.2f}',ha='center',fontsize=8)
save(2)
fig,axs=plt.subplots(1,2,figsize=(8,3.3),sharey=True)
for j,a in enumerate(axs):
 title(a,['a   Ca = 426','b   Ca = 500'][j]);ticks(a)
 for k,color,label in [(0,'#abd9d4','Mean response'),(6,sea,'All six taxa')]:
  vals=[sum(r[1]==j+2 and r[4]>=k for r in z['pass']) for z in d]
  a.bar(x,vals,color=color,width=.68,label=label)
  if not k:
   for i,y in enumerate(vals):a.text(i,y+.6,str(y),ha='center')
 a.set_ylim(0,39)
axs[0].legend(frameon=False);axs[0].set_ylabel('Qualifying transects of 178')
save(3)
fig,axs=plt.subplots(1,2,figsize=(8,3.4),sharey=True)
r=sorted(d[5]['pass']);y=np.arange(len(r))
for j,a in enumerate(axs):
 title(a,['a   Whole blade','b   Attached amphipods'][j])
 for k,col,lab,mark in [(0,sea,'Drag','o'),(1,red,['Root moment','Torque'][j],'D')]:
  a.scatter([v[3][2*j+k] for v in r],y,label=lab,color=col,marker=mark,s=32)
 a.set_xlabel('Change with flexibility (%)');a.set_xlim([(-65,0),(0,105)][j]);a.set_ylim(-.6,6.65)
 a.legend(frameon=False,ncol=2,loc='upper left')
axs[0].set_yticks(y,['SD '+str(v[0]) for v in r])
save(4)
fig,(a,b)=plt.subplots(1,2,figsize=(8.5,3.7))
title(a,'a   Balanced prediction gain');ticks(a)
for k,l in enumerate(['Detection · region','Detection · site','Share · region','Share · site']):
 a.plot(x,[z['gain'][k] for z in d],['o-','s--','o-','s--'][k],color=[sea,red][k//2],label=l,ms=4)
a.set_ylim(0,8.7);a.legend(frameon=False,ncol=2,fontsize=7.5)
a.set_ylabel('MSE reduction vs area model (%)')
title(b,'b   Held-out regions under M5')
for k,l in enumerate(['seen','share']):
 v=[100*(1-u[5]['hold']/u[5]['area']) for u in d[5]['field'] if u[1]==l and u[2]=='region' and u[3] in ['BB','OR','SD','WA']]
 bars=b.bar(np.arange(4)+.36*(k-.5),v,.35,color=[sea,red][k],label=['Detection','Share'][k])
 b.bar_label(bars,fmt='%.2f',fontsize=7,padding=2)
b.set_xticks(range(4),['BB','OR','SD','WA']);b.legend(frameon=False,ncol=2);b.set_ylim(0,20);b.set_ylabel('MSE reduction (%)')
save(5)
