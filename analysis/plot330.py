from pathlib import Path
import json,numpy as np,matplotlib.pyplot as plt
r=json.loads(Path('results/spacing330.json').read_text())
t=[]
for a,b in zip(r['site_data'][::2],r['site_data'][1::2]):
    a,b=sorted([a,b],key=lambda x:x['gap'])
    if not a['mesograzers_med_size'] or not b['mesograzers_med_size']:continue
    t.append((b['gap']/a['gap'],a['Site_Code'],a['mesograzers_med_size'],b['mesograzers_med_size']))
x,k,y,z=map(np.array,zip(*sorted(t)))
plt.rcParams.update({'font.size':9,'svg.fonttype':'none'})
fig,(a,b)=plt.subplots(2,1,figsize=(10,5.6),sharex=True,gridspec_kw={'height_ratios':[1,1.6]})
fig.subplots_adjust(left=.09,right=.97,bottom=.19,top=.80,hspace=.13)
fig.text(.06,.92,'Do wider gaps correspond to larger grazers?',size=17,weight='bold',color='#17334a')
fig.text(.06,.855,'24 pairs of eelgrass meadows ordered by the ratio of modeled gap widths',size=11)
col=np.where(z>y,'#007e79',np.where(z<y,'#bd5528','#8997a1'))
a.bar(k,x-1,bottom=1,color='#536e85',width=.62)
a.set(ylabel='Gap ratio',yticks=[1,2,3],ylim=(1,3.6))
b.axhline(0,color='#708090',lw=.8)
b.vlines(k,0,np.log2(z/y),color=col,lw=2)
b.scatter(k,np.log2(z/y),s=43,c=col,zorder=4)
b.set(yticks=[-1,0,1,2],yticklabels=['0.5×','1×','2×','4×'],ylabel='Median sieve size ratio',ylim=(-1.25,2.05))
for ax in [a,b]:
    ax.set_xlim(-.6,len(k)-.4)
    ax.spines[['top','right','left']].set_visible(False)
    ax.tick_params(length=0,pad=5)
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#dce4e9')
fig.text(.085,.082,'Ratios compare the wider-gap meadow with its partner. Above 1×, the median sieve class is larger in the wider-gap meadow.')
fig.text(.085,.04,'ZEN 2014 • BCO-DMO 712069    |    Gaps assume a square grid. Shoot density alone gives the same ordering within each pair.')
fig.savefig('spacing330.svg')
