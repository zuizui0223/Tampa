import json, numpy as np, matplotlib.pyplot as plt
from pathlib import Path
r=json.loads(Path('results/biomass329.json').read_text())
plt.rcParams.update({'svg.fonttype':'none','font.size':9})
fig,(a,b)=plt.subplots(1,2,figsize=(10.8,4.8),gridspec_kw={'width_ratios':[1.3,1]})
fig.subplots_adjust(left=.075,right=.97,bottom=.21,top=.72,wspace=.48)
blue='#124365'
teal='#007D72'
orange='#C46B2B'
fig.text(.055,.9,'Does lower shoot density offset longer leaves?',fontsize=18,weight='bold',color=blue)
fig.text(.055,.82,'Each point compares the longer-leaf meadow with the shorter-leaf meadow in one ZEN 2014 region.',fontsize=11)
for ax in (a,b):
    ax.spines[['right','top']].set_visible(False)
    ax.tick_params(length=0,pad=5)
for p in r['pairs']:
    u=np.sign(np.diff(p['leaf'])[0])
    x,y=[u*np.diff(p[k])[0] for k in ['density','mass']]
    a.scatter(x,y,color=teal if x<0 else orange,marker='o' if p['km']<=25 else '^',s=50,edgecolor='white',zorder=3)
a.axvline(0,c='#D2DAE1')
a.axhline(0,c=blue,lw=1)
a.set_xticks([-3,-2,-1,0,1,2],['⅛','¼','½','1','2','4'])
a.set_yticks([-1,0,1,2],['½','1','2','4'])
a.set(xlabel='Shoot density ratio',ylabel='Aboveground dry mass ratio')
a.set_title('A    Paired meadow ratios (log scale)',loc='left',weight='bold',color=blue)
b.set_title('B    Prediction error reduction',loc='left',weight='bold',color=blue)
b.axvline(0,c=blue,lw=1)
for i,k in enumerate(['all','near25']):
    for j,v in enumerate([r['incremental'][k]['sum']['gain'],r['width_added'][k]['gain']]):
        b.barh(3-2*i-j,v,color=[blue,teal][j],height=.58)
        b.text(max(v,0)+.6,3-2*i-j,f'{v:+.1f}%',va='center')
b.set_yticks([3,2,1,0],['All 25  ·  Separate','All 25  ·  Width','Near 17  ·  Separate','Near 17  ·  Width'])
b.set(xlim=(-2,30),xlabel='Change relative to leaf length × density')
fig.text(.05,.09,'Circles show pairs ≤25 km apart. Triangles show more distant pairs. A ratio of 1 indicates equal values.')
fig.text(.05,.045,'Separate fits distinct coefficients for leaf length and density. Width adds sheath width to the product model.')
fig.savefig('biomass329.svg')
