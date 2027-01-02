"""Rebuild interaction-centred manuscript figures from frozen machine-readable results.
Run from eelgrass-mechanics: python paper/figures_interaction.py
"""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
R=Path('results'); P=Path('paper')
def load(name):return json.loads((R/name).read_text())
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.titlesize':12,'axes.labelsize':11,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False,'figure.dpi':160,'savefig.facecolor':'white'})
green='#19736a'; brown='#b85a40'; navy='#29435b'; grey='#71808b'; gold='#bc9451'
def finish(fig,n):
 fig.savefig(P/f'interaction_fig{n}.svg',bbox_inches='tight',pad_inches=.12)
 fig.savefig(P/f'interaction_fig{n}.png',bbox_inches='tight',pad_inches=.12)
 plt.close(fig)
def label(ax,s):ax.set_title(s,loc='left',fontweight='bold')
def err(ax,x,y,lo,hi,**kw):ax.errorbar(x,y,yerr=[np.asarray(y)-np.asarray(lo),np.asarray(hi)-np.asarray(y)],**kw)
# Fig. 1 — conceptual design with source/measurement separation.
fig,ax=plt.subplots(figsize=(11,5.0));ax.set(xlim=(0,11),ylim=(0,5));ax.axis('off')
def box(x,y,w,h,s,fc,ec=navy):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.06,rounding_size=.12',facecolor=fc,edgecolor=ec,lw=1.1))
 ax.text(x+w/2,y+h/2,s,ha='center',va='center',fontsize=11,color=navy)
def arrow(x,y,u,v,col=navy):ax.add_patch(FancyArrowPatch((x,y),(u,v),arrowstyle='-|>',mutation_scale=15,lw=1.5,color=col))
ax.text(0.2,4.73,'Mechanical experiment',fontweight='bold',color=navy,fontsize=13)
ax.text(7.45,4.73,'Independent feeding / field evidence',fontweight='bold',color=navy,fontsize=13)
box(.18,3.54,2.0,.75,'Same wave\nand geometry','#e9f1f4');box(2.8,3.54,2.15,.75,'Flexible vs stiff\nleaf','#e0efec');box(5.57,3.54,1.65,.75,'Retained\nopportunity','#e0efec');arrow(2.18,3.92,2.8,3.92);arrow(4.95,3.92,5.57,3.92)
box(7.9,3.54,2.8,.75,'Epiphyte / live tissue\nconsumption assays','#f4f0e8');arrow(7.22,3.92,7.9,3.92)

arrow(8.65,3.52,7.4,2.75,green);arrow(9.6,3.52,9.86,2.75,brown)
box(6.0,1.8,2.8,.85,'Epiphyte removal\nPotential host benefit','#e2f1e9',green)
box(9.01,1.8,1.8,.85,'Live tissue loss\nHost cost','#f8e8df',brown)
box(.18,1.8,2.0,.85,'Body length\n(measured)','#edf1f3')
box(2.8,1.8,2.15,.85,'Size-specific\nholding × intake','#e0efec')
arrow(2.18,2.23,2.8,2.23);arrow(3.87,2.65,6.05,3.5)
ax.text(.2,.96,'Both feeding functions can be retained; consumer size and food identity shape their consequences.',color=navy,fontsize=12)
ax.text(.2,.55,'Net plant effect is not set by flexibility alone; a joint host-response experiment is still needed.',color=grey,fontsize=11)
finish(fig,1)
# Fig. 2 wave-level paired experimental design and crossover decomposition.
matched=load('matched601.json')['601']['rows'];arms=np.array([next(r[3][:3] for r in matched if r[:3]==['arm',cl,arm]) for cl,arm in [(1,0),(1,3),(2,3)]])
contr=[next(r for r in matched if r[:4]==['contrast',cl,'pooled','all']) for cl in (1,2)]
fig,axs=plt.subplots(1,2,figsize=(10,4),layout='constrained');ax=axs[0];x=np.arange(3)
for i,(c,l) in enumerate([(green,'Flexible'),(brown,'Rigid')]):
 ax.plot(x,arms[:,i],'-o',lw=2.2,label=l,color=c)
 for k,y in enumerate(arms[:,i]):ax.annotate(f'{y:.1f}%',(k,y),xytext=(0,8 if i==0 else -14),textcoords='offset points',ha='center',color=c,fontsize=10)
ax.set(xticks=x,xticklabels=['Regular','Swash','Flume\nfluctuations'],ylim=(0,110),xlim=(-.32,2.32),ylabel='Activity opportunity (%)');ax.legend(frameon=False,loc='lower left');label(ax,'A  Same blades, different velocity shapes')
ax=axs[1];xm=np.arange(3);w=.32
for i,(r,c,l) in enumerate(zip(contr,[green,navy],['Swash','Flume fluctuations'])):
 vals=np.asarray(r[5][:3]);ci=np.array(r[7][:3]);xx=xm+(i-.5)*w
 ax.bar(xx,vals,width=w,color=c,label=l,alpha=.88);err(ax,xx,vals,ci[:,0],ci[:,1],fmt='none',ecolor=navy,capsize=3,lw=1)
ax.axhline(0,color=grey,lw=.8);ax.set(xticks=xm,xticklabels=['Net increase','Velocity\ndistribution','Temporal\norder'],ylabel='Change in flexible advantage (pp)');ax.legend(frameon=False,fontsize=9);label(ax,'B  Distribution and order crossover')
finish(fig,2)
# Fig. 3 separately normalized feeding potential and paired gains.
sel=load('select495.json');roles=['best_epi','best_eel'];vals=np.array([next(r[2] for r in sel['493'] if r[:2]==['week',k]) for k in roles])*100
fig,axs=plt.subplots(1,2,figsize=(10,4),layout='constrained');ax=axs[0]
for i,(col,l) in enumerate([(green,'Epiphyte removal'),(brown,'Live eelgrass consumption')]):
 for f in range(4):
  x=np.arange(3)+f*3.8;ax.plot(x,vals[i,f*3:f*3+3],'-o',lw=1.8,ms=4,color=col,label=l if f==0 else None)
ax.set(xticks=[1,4.8,8.6,12.4],xticklabels=['Ref. waves','Ref. + current','1.5× waves','1.5× + current'],ylabel='Retained initial potential (%)',ylim=(35,100));ax.legend(frameon=False,fontsize=9);label(ax,'A  Each triplet: soft, reference, stiff')
ax=axs[1];x=np.arange(4);width=.32
for i,(col,l,tg) in enumerate([(green,'Epiphyte removal','soft_minus_stiff_epi'),(brown,'Live eelgrass consumption','soft_minus_stiff_eel')]):
 v=next(r[2] for r in sel['495'] if r[:2]==['all',tg]);ax.bar(x+(i-.5)*width,v,width=width,color=col,label=l)
ax.set(xticks=x,xticklabels=['Ref.','+ current','1.5×','1.5× +\ncurrent'],ylabel='Soft minus stiff gain (pp)',ylim=(0,8));ax.annotate('6.46 / 6.42 pp',xy=(3,6.48),xytext=(2.25,7.3),arrowprops={'arrowstyle':'-','color':grey},ha='center',fontsize=10);label(ax,'B  No preference for one function')
finish(fig,3)
# Fig. 4 parallel empirical pathways (no pooled effect size).
sw=load('switch490.json');rec=next(x for x in sw['488'] if x[0]=='epi');d=rec[2]
names=sorted(d['+']);r=np.array([np.exp(np.mean([2*np.arctanh(d[k][n]) for k in ('+','-')])) for n in names]);order=np.argsort(r)
fig,axs=plt.subplots(1,2,figsize=(9.6,4.8),gridspec_kw={'width_ratios':[1.4,1]},layout='constrained');ax=axs[0]
ax.axvline(1,color=grey,lw=1);ax.scatter(r[order],np.arange(len(r)),s=36,c=np.where(r[order]<1,green,brown));ax.set(yticks=np.arange(len(r)),yticklabels=np.array(names)[order],xlabel='Chlorophyll ratio (access / deterrence)',xscale='log');ax.axvline(np.exp(np.log(r).mean()),color=green,ls='--',lw=1.4);label(ax,'A  ZEN grazer-access experiment');ax.set_xticks([.2,.3,.5,.75,1,1.3]);ax.set_xticklabels(['0.2','0.3','0.5','0.75','1.0','1.3']);ax.text(.02,.97,'12 of 15 sites lower; ratio = 0.784',transform=ax.transAxes,va='top',color=navy,fontsize=9)
ax=axs[1];ax.bar([0,1],[-47,-28],color=[green,brown],width=.57);ax.axhline(0,color=grey,lw=.8);ax.set(xticks=[0,1],xticklabels=['Epiphytes per\nplant mass','Eelgrass\nmass'],ylabel='Approx. change vs control (%)',ylim=(-60,5));label(ax,'B  A. valida mesocosms');ax.text(.5,-53,'First 15 days',ha='center',fontsize=10,color=grey);ax.text(0,-44,'−47%',ha='center',va='bottom',color='white',fontweight='bold');ax.text(1,-25,'−28%',ha='center',va='bottom',color='white',fontweight='bold')
finish(fig,4)
# Fig. 5 new body-size link and independent Chesapeake size structure.
s=load('size632.json');l=np.array(s['sizes']);curve=s['curve'];fig,axs=plt.subplots(2,3,figsize=(13,7.3),layout='constrained');ax=axs[0,0]
ax.plot(l,curve['dry'],color=navy,lw=2);ax.fill_between(l,curve['lo'],curve['hi'],color=grey,alpha=.22);ax.scatter([r['size'] for r in s['groups']],[r['raw_dry'] for r in s['groups']],color=navy,marker='D',s=28,label='Observed quartile mean');ax.set(xlabel='A. valida length (mm)',ylabel='Dry mass loss (mg/day)');ax.legend(frameon=False,fontsize=8);label(ax,'A  No-choice macroalgal intake')
for ax,field,yl,lab in [(axs[0,1],'holding','Mean retained opportunity','B  Mechanical opportunity'),(axs[0,2],'potential','Intake-weighted opportunity','C  Potential feeding function')]:
 for sc,col,name in [(2,green,'Flexible'),(3,brown,'Stiff')]:
  row=next(r for r in s['scenarios'] if r['subset']=='all' and r['metric']=='cumulative' and r['scenario']==sc)
  ax.plot(l,row[field],color=col,marker='o',ms=3,lw=2,label=name)
 ax.set(xlabel='A. valida length (mm)',ylabel=yl);label(ax,lab)
 if field=='holding':ax.set_ylim(0,1.02);ax.legend(frameon=False,fontsize=9)
ax=axs[1,1];s28=load('size628.json')[0]['log'];species=['Ampithoe longimana','Caprella penantis','Cymadusa compta','Elasmopus levis','Gammarus mucronatus']
short=['A. longimana','C. penantis','C. compta','E. levis','G. mucronatus']
rows=[np.array(json.loads(next(r.split(' grass ',1)[1] for r in s28 if r.startswith('full '+sp+' grass ')))) for sp in species]
for i,(a,n) in enumerate(zip(rows,short)):ax.plot(np.arange(4)+1,a[:4,0],'-o',ms=3,label=n,alpha=.8)
ax.axhline(0,color=grey,lw=.8);ax.set(xticks=[1,2,3,4],xlabel='Species-relative sieve rank quartile',ylabel='Share slope (pp / grass doubling)');ax.plot(np.arange(4)+1,np.mean([a[:4,0] for a in rows],axis=0),'--o',color=navy,lw=2.4,ms=4,label='Mean');label(ax,'E  Chesapeake size composition');ax.legend(frameon=False,fontsize=7,ncol=2)
ax=axs[1,2];s29=load('size629.json')['log'];a=np.array(json.loads(next(r.split('five ',1)[1] for r in s29 if r.startswith('full external five '))))
i=[4,5,6,7];xx=np.arange(len(i));err(ax,xx,a[i,0],a[i,1],a[i,2],fmt='o',color=navy,capsize=3)
ax.axhline(0,color=grey,lw=.8);ax.set(xticks=xx,xticklabels=['Middle','Tails','Middle −\ntails','Total'],ylabel='Log₂(1 + count) slope');label(ax,'F  Chesapeake count response')
ax=axs[1,0];delta=next(r for r in s['deltas'] if r['subset']=='all' and r['metric']=='cumulative' and r['forcing']==1)
vals=[r['adjusted_gain'] for r in delta['quarters']];ax.bar(np.arange(1,5),vals,color=green,width=.55);ax.axhline(0,color=grey,lw=.8);ax.set(xticks=[1,2,3,4],xlabel='A. valida measured length quartile',ylabel='Flexible − stiff potential');label(ax,'D  Size-specific contribution')
finish(fig,5)

