import json,numpy as np, matplotlib.pyplot as p
p.rcParams.update({'svg.fonttype':'none','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#bbc5cc','text.color':'#223343'})
d=json.load(open('results/select495.json'))
r={k:np.array(v) for t,k,v,*_ in d['493'] if t=='week' and k!='perm'}
f,(a,b)=p.subplots(1,2,figsize=(10.5,4.2),layout='constrained')
cols=['#00796B','#b14624']
keys=['all','noncap','builders','free','BB','OR','SD','WA']
for i,(q,name) in enumerate([(1,'Reference waves'),(10,'1.5× waves + current')]):
 y=np.arange(8)+.24*i
 a.scatter([r[k][q] for k in keys],y,c=cols[i],s=35,label=name,zorder=3)
a.set_yticks(np.arange(8)+.12,['All 11','Excl. Caprella','Builders','Non-builders','Bodega Bay','Oregon','San Diego','Washington'])
a.invert_yaxis()
a.axvline(0,c='#82919a',lw=1)
a.axhline(3.6,c='#bcc9cc',lw=.7)
a.set_xlim(-17,8)
a.set_xlabel('No detected leaf feeding − dual feeders (pp)')
a.set_title('A   Retention difference at reference EI',loc='left',weight='bold',fontsize=11)
for j,(k,name) in enumerate([('best_epi','Epiphyte removal'),('best_eel','Leaf consumption')]):
 for i in range(4):
  x=i+np.array([-.23,0,.23])
  b.plot(x,r[k][3*i:3*i+3]*100,'o-' if not j else 's--',c=cols[j],ms=6 if not j else 4,label=name if i==0 else None)
b.set_xticks(range(4),['1×','1× + flow','1.5×','1.5× + flow'])
b.set_xlabel('Wave multiplier   ·   soft to stiff within each set')
b.set_ylabel('Assay-weighted retention (%)')
b.set_title('B   Potential feeding capacity retained',loc='left',weight='bold',fontsize=11)
for ax in (a,b):
 ax.legend(loc='upper center',bbox_to_anchor=(.5,-.19),frameon=False,ncol=2,fontsize=9)
 ax.grid(axis='y',color='#dae3e7',lw=.5);ax.set_axisbelow(True)
f.savefig('paper/select495.svg')