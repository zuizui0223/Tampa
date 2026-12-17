from pathlib import Path
import json,numpy as np,matplotlib.pyplot as plt
r=json.loads(Path('results/risk331.json').read_text())
fig,(a,b)=plt.subplots(1,2,figsize=(10,4.8),gridspec_kw={'width_ratios':[1,1.3]})
plt.rcParams.update({'svg.fonttype':'none','font.size':10})
fig.subplots_adjust(top=.73,bottom=.22,wspace=.55,left=.14,right=.965)
fig.text(.04,.9,'Does thinning change the size gradient in prey loss?',size=16,weight='bold',color='#193751')
fig.text(.04,.82,'ZEN2 2015   /   14 sites   /   2,213 tethered amphipods and isopods',size=11)
def show(ax,rows,title):
    ax.axvline(0,color='#8b9aa1',ls='--')
    ax.set_title(title,loc='left',color='#193751',weight='bold',size=11)
    for i,(label,v) in enumerate(rows):
        ax.plot(v['ci'],[i,i],lw=2,color='#297873')
        ax.scatter(v['mean'],i,c='#193751',s=36,zorder=3)
    ax.set(yticks=range(len(rows)),yticklabels=[l for l,v in rows],ylim=(len(rows)-.5,-.5))
    ax.spines[['left','top','right']].set_visible(False)
    ax.tick_params(length=0,pad=5)
show(a,[(n,r['main'][k]) for n,k in [('Intact','Amb'),('50% thinned','Fifty'),('80% thinned','Eighty')]],'A    Loss per SD of prey size')
show(b,[(n,r[k]['Eighty_diff']) for n,k in [('All sites','main'),('Complete sites','complete'),('Amphipods','amphipods'),('Size ranks','rank'),('2–20 mm','range_2_20')]],'B    Change after 80% thinning')
fig.text(.06,.085,'Points show mean slopes or changes in slopes in percentage points. Lines show 95% site bootstrap intervals.',size=9)
fig.text(.06,.035,'Negative values in A indicate lower loss for larger prey. Positive values in B indicate a more positive slope after thinning.',size=9)
fig.savefig('risk331.svg')
