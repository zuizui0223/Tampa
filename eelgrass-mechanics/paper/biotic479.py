from pathlib import Path
import matplotlib.pyplot as p,json,numpy as np
root=Path(__file__).resolve().parent
d=json.loads((root.parent/'results'/'biotic479.json').read_text())
r=d['476M5']
p.rcParams.update({'svg.fonttype':'none','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'text.color':'#183348','axes.titleweight':'bold','axes.titlesize':10})
fig,(a,b)=p.subplots(1,2,figsize=(9.2,3.4),gridspec_kw={'width_ratios':[1.3,1]})
s=[t for t in r if t[1]=='sites' and t[4]==3]
for j,t in enumerate(s):
 _,_,out,axis,_,_,n,k,(lo,hi)=t
 v=next(z[4] for z in r if z[1:4]==[out,axis,'balanced'])
 m=100*(1-v[10]/v[3]);y=3-j
 c='#007e79' if j<2 else '#be5233'
 a.plot([lo,hi],[y,y],c=c,lw=2)
 a.scatter(m,y,c=c,s=32)
 a.text(4.65,y,f'{k}/{n}',va='center')
a.set_yticks([3,2,1,0],['Detection · region','Detection · site','Share · region','Share · site'])
a.set(xlim=(0,5.55),ylim=(-.55,3.65),xlabel='Reduction in squared error (%)')
a.text(4.55,3.38,'Sites',fontsize=8)
a.set_title('a   Adding holding area after algal interactions',loc='left',pad=12)
for j,name in enumerate(['num','five','grazing']):
 t=next(t for t in d['478M5'] if t[1:5]==['tide','epi',name,1])
 for k,(val,c) in enumerate([(t[5],'#007e79'),(t[8][1],'#be5233')]):
  b.scatter(val,2-j+.09-.18*k,c=c,marker=['o','D'][k],label=None if j else ['All paired regions','Omit San Diego'][k])
b.axvline(0,color='#9cb3bb',lw=.9)
b.set_yticks([2,1,0],['All six','Five assayed','Rate weighted'])
b.set(xlim=(-.76,.74),ylim=(-.55,3.1),xlabel='Lagged epiphyte coefficient (standardized)')
b.legend(frameon=False,fontsize=8,loc='upper left')
b.set_title('b   Epiphytes and next-year counts',loc='left',pad=12)
fig.tight_layout(pad=1.5)
fig.savefig(root/'biotic479.svg')
fig.savefig(root/'biotic479.png',dpi=115)
