import numpy as np,matplotlib.pyplot as plt,json
from matplotlib.ticker import ScalarFormatter,NullLocator
from pathlib import Path
r=json.loads(Path('results/height328.json').read_text())
a=r['zen_pairs']
l,d=[np.log2(np.array([x[k] for x in a]).reshape(-1,2)) for k in ('Longest_Leaf_Length_cm','Mean_Shoots_Zmarina_per_m2')]
fig,ax=plt.subplots(1,2,figsize=(10,4.7))
plt.rcParams['svg.fonttype']='none'
fig.subplots_adjust(top=.76,bottom=.22,left=.095,right=.965,wspace=.33)
fig.text(.045,.91,'Eelgrass leaf length and shoot density',fontsize=17,weight='bold',color='#183649')
fig.text(.045,.84,'ZEN 2014   /   50 meadows grouped into 25 regional pairs',fontsize=11,color='#436173')
teal='#007e79'
for p in ax:
    p.spines[['top','right']].set_visible(False)
    p.grid(axis='y',color='#e3eaec')
    p.set_axisbelow(True)
    p.tick_params(length=0,pad=6,colors='#284656')
p=ax[0]
x,y=l.mean(1),d.mean(1)
p.set(xscale='log',yscale='log',xlabel='Mean longest leaf length (cm)',ylabel='Shoot density (per m²)')
p.set_xticks([20,40,80,160]);p.set_yticks([50,100,200,400,800,1600])
for axis in [p.xaxis,p.yaxis]:axis.set_major_formatter(ScalarFormatter());axis.set_minor_locator(NullLocator())
p.scatter(2**x,2**y,s=44,c=teal,edgecolors='white',zorder=3)
p.plot(2**np.sort(x),2**np.polyval(np.polyfit(x,y,1),np.sort(x)),color='#183649',lw=1.4)
p.set_title('A    Regional geometric means',loc='left',weight='bold',fontsize=12)
p=ax[1]
dy=np.diff(d).ravel()*np.sign(np.diff(l).ravel())
km=np.array([r['km'][x['Site_Code']] for x in a[::2]])
p.axhline(0,color='#183649',lw=1)
for mask,c,label in [(km<=25,teal,'≤25 km'),(km>25,'#c57035','>25 km')]:
    p.scatter(np.abs(np.diff(l).ravel())[mask],dy[mask],c=c,s=45,edgecolors='white',label=label)
p.set_title('B    Paired meadows by leaf length',loc='left',weight='bold',fontsize=12)
p.set(xlabel='Leaf length ratio (log₂)',ylabel='Shoot density ratio (log₂)')
p.legend(frameon=False,loc='upper right',fontsize=9)
fig.text(.05,.037,'Below zero in B, the meadow with longer leaves has fewer shoots per m². Each point represents one pair.',fontsize=10,color='#436173')
fig.savefig('height328.svg')
