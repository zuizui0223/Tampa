import json,numpy as np,matplotlib.pyplot as plt
d=json.load(open('results/time516.json'))
plt.rcParams.update({'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False,'font.size':9,'axes.edgecolor':'#87959e','text.color':'#1c3542'})
f,ax=plt.subplots(2,3,figsize=(11.7,6.2),layout='constrained')
blue='#20756e';red='#bc552d';gold='#d79613'
for i,(k,title) in enumerate([('ulva','A    Ulva cover (%)'),('bites','B    Leaves with bite marks (%)'),('area','C    Leaf area index')]):
 a=ax[0,i]
 for m,col in [('High',red),('Low',blue)]:
  _,_,_,y,se=next(r for r in d['512'] if r[:3]==['time',m,k])
  a.errorbar([0,1,2,3,4,6][-len(y):],y,yerr=se,color=col,fmt='o-',capsize=2,label=m+' nutrient origin',ms=4)
 a.set_xticks([0,1,2,3,4,6]);a.set_xlabel('Week');a.set_title(title,loc='left',weight='bold',fontsize=10)
ax[0,0].legend(frameon=False,fontsize=8)
u,b,z=np.array(next(r[1] for r in d['512'] if r[0]=='matrix')).transpose(1,0,2)
for a,x,y,lab,yl,t in [(ax[1,0],u[:,2],b[:,3],'Week 3 Ulva cover (%)','Week 4 bite marks (%)','D    Prior food availability'),(ax[1,1],b[:,3],100*(z[:,4]/z[:,3]-1),'Week 4 bite marks (%)','LAI change, weeks 4–6 (%)','E    Subsequent leaf loss')]:
 for j,col in enumerate([gold,blue,red,'#575798']):
  a.plot(x[2*j:2*j+2],y[2*j:2*j+2],'o-',color=col,ms=5,lw=1)
 a.set_xlabel(lab);a.set_ylabel(yl);a.set_title(t,loc='left',weight='bold',fontsize=10)
a=ax[1,2]
r=next(x for x in d['507'] if x[:2]==['avg',9])
for i,sp in enumerate(['A. lacertosa','A. valida']):
 j=[1,3][i]
 a.bar(i-.16,r[3][j],.32,color='#99a7ad',label='Stiff' if i==0 else None)
 a.bar(i+.16,r[2][j],.32,color=blue,label='Flexible' if i==0 else None)
a.set_xticks([0,1],['A. lacertosa','A. valida']);a.set_ylabel('Retained exposure equivalents');a.set_ylim(0,115);a.legend(frameon=False,ncol=2,fontsize=8)
a.set_title('F    Simulated retention',loc='left',weight='bold',fontsize=10)
for a in ax.flat:
 a.set_axisbelow(True);a.grid(axis='y',lw=.5,color='#dee5e9')
f.savefig('paper/time516.svg')