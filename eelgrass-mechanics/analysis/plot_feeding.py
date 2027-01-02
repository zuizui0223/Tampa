import json,numpy as np,matplotlib.pyplot as plt
d=json.load(open('results/feeding505.json'))
plt.rcParams.update({'svg.fonttype':'none','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#94a5af','text.color':'#203442'})
f,(a,b,c)=plt.subplots(1,3,figsize=(11,3.7),layout='constrained')
p=json.loads(next(x[1] for x in d['502'] if x[0]=='pops'))
names=sorted(p['mean'],key=p['mean'].get)
x=np.arange(1,len(names)+1)
a.errorbar(x,[p['mean'][k] for k in names],yerr=[p['std'][k]/p['count'][k]**.5 for k in names],fmt='o',ms=3,lw=.85,color='#10766c',ecolor='#91b9b4')
a.set_ylabel('Dry mass consumed (mg / mm / day)')
a.set_xlabel('Food source codes ranked by mean')
a.set_title('A   A. valida on Gracilaria',loc='left',weight='bold',fontsize=10)
for ax,sp,label in [(b,'Ampithoe valida','B   A. valida'),(c,'Ampithoe lacertosa','C   A. lacertosa')]:
 for i,axis in enumerate(['site','region']):
  z=next(r[5] for r in d['503'] if r[:4]==[axis,sp,1,5])
  v=np.array(z)[:,0]
  ax.bar(np.arange(4)+(i-.5)*.36,v,.35,label=axis.capitalize()+' held out',color=['#17776e','#b75231'][i])
 ax.set_xticks(range(4),['Additive','H × food','Pairwise','Three-way'],rotation=22,ha='right')
 ax.set_ylim(0,.54)
 ax.set_ylabel('Mean squared prediction error')
 ax.set_title(label+'   |   Blade area change',loc='left',weight='bold',fontsize=10)
 ax.legend(frameon=False,fontsize=8)
for ax in (a,b,c):
 ax.grid(axis='y',lw=.5,color='#dae3e7');ax.set_axisbelow(True)
f.savefig('paper/feeding505.svg')