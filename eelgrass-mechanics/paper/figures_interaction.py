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
R=Path('results'); P=Path('paper'); F=P/'submission'/'figures'; F.mkdir(parents=True,exist_ok=True)
def load(name):return json.loads((R/name).read_text())
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.titlesize':12,'axes.labelsize':11,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False,'figure.dpi':160,'savefig.facecolor':'white'})
green='#19736a'; brown='#b85a40'; navy='#29435b'; grey='#71808b'; gold='#bc9451'
def finish(fig,n):
 fig.savefig(P/f'interaction_fig{n}.svg',bbox_inches='tight',pad_inches=.12)
 fig.savefig(P/f'interaction_fig{n}.png',bbox_inches='tight',pad_inches=.12)
 fig.savefig(F/f'Figure_{n}.pdf',bbox_inches='tight',pad_inches=.12)
 plt.close(fig)
def label(ax,s):ax.set_title(s,loc='left',fontweight='bold')
def err(ax,x,y,lo,hi,**kw):ax.errorbar(x,y,yerr=[np.asarray(y)-np.asarray(lo),np.asarray(hi)-np.asarray(y)],**kw)
# Fig. 1 — conceptual co-amplification and conditional sign.
fig,axs=plt.subplots(1,2,figsize=(12.4,5.3),gridspec_kw={'width_ratios':[1.55,1]},layout='constrained')
ax=axs[0];ax.set(xlim=(0,10),ylim=(0,6));ax.axis('off');label(ax,'A  Habitat traits enable consumer functions')
def box(x,y,w,h,s,fc,ec=navy):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.04,rounding_size=.1',facecolor=fc,edgecolor=ec,lw=1.1))
 ax.text(x+w/2,y+h/2,s,ha='center',va='center',fontsize=10.5,color=navy)
def arrow(x,y,u,v,col=navy):
 ax.add_patch(FancyArrowPatch((x,y),(u,v),arrowstyle='-|>',mutation_scale=13,lw=1.4,color=col))
box(.1,4.7,2.7,.8,'Host trait × forcing\n(compliance, flow)','#e9f1f4')
box(3.55,4.7,2.6,.8,'Retained opportunity\nH(s, w)','#e0efec')
box(7.1,4.7,2.8,.8,'Consumer traits\n(size, diet, capacity)','#f4f0e8')
arrow(2.8,5.1,3.55,5.1);arrow(7.1,5.1,6.15,5.1);ax.text(6.63,5.31,'size',ha='center',fontsize=9,color=grey)
box(3.55,3.15,2.6,.82,'Potential function\nI = Σ N H f','#e0efec')
arrow(4.85,4.7,4.85,3.97);arrow(8.1,4.7,6.15,3.66)
box(.1,1.65,4.05,.82,'Remove host competitors\n(e.g. epiphytes)','#e2f1e9',green)
box(5.55,1.65,4.35,.82,'Consume host tissues\n(e.g. eelgrass)','#f8e8df',brown)
arrow(3.95,3.15,2.15,2.47,green);arrow(5.75,3.15,7.7,2.47,brown)
ax.text(2.1,1.31,'Potential benefit (+)',ha='center',color=green,fontweight='bold',fontsize=10.5)
ax.text(7.72,1.31,'Potential cost (−)',ha='center',color=brown,fontweight='bold',fontsize=10.5)
ax.text(5,.67,'Role gain:  ΔPₖ = Σ wᵢₖ Gᵢ',ha='center',fontsize=11,color=navy)
ax.text(5,.20,'Relative feeding weights allocate the mechanical gain among functions.',ha='center',fontsize=9.4,color=grey)
ax=axs[1]
# Illustrative two-type cases: common gain, then heterogeneous G with two weight alignments.
x=np.arange(3);width=.32
G=np.array([[5,5],[2,8],[2,8]])
wE=np.array([[.8,.2],[.8,.2],[.2,.8]]);wL=1-wE
vE=(G*wE).sum(1);vL=(G*wL).sum(1)
for vals,off,col,lab in [(vE,-width/2,green,'Epiphyte removal'),(vL,width/2,brown,'Host-tissue consumption')]:
 ax.bar(x+off,vals,width=width,color=col,label=lab)
 for xx,y in zip(x+off,vals):ax.text(xx,y+.14,f'{y:.1f}',ha='center',fontsize=9,color=col)
ax.set(xticks=x,xticklabels=['Equal gains\n(5, 5)','Unequal gains\nE weights low gain','Same unequal gains\nE weights high gain'],ylabel='Illustrative pathway gain',ylim=(0,8.7),xlim=(-.55,2.55))
ax.tick_params(axis='x',labelsize=8.6);label(ax,'B  Trait alignment biases shared gains');ax.legend(frameon=False,fontsize=9,loc='upper left')

finish(fig,1)
# Fig. 2 wave-level paired experimental design and crossover decomposition.
matched=load('matched601.json')['601']['rows'];arms=np.array([next(r[3][:3] for r in matched if r[:3]==['arm',cl,arm]) for cl,arm in [(1,0),(1,3),(2,3)]])
contr=[next(r for r in matched if r[:4]==['contrast',cl,'pooled','all']) for cl in (1,2)]
fig=plt.figure(figsize=(10,7.4),layout='constrained');gs=fig.add_gridspec(2,2,height_ratios=[1,1.05]);ax=fig.add_subplot(gs[0,:]);x=np.arange(3)
for i,(c,l) in enumerate([(green,'Flexible'),(brown,'Rigid')]):
 ax.plot(x,arms[:,i],'-o',lw=2.2,label=l,color=c)
 for k,y in enumerate(arms[:,i]):ax.annotate(f'{y:.1f}%',(k,y),xytext=(0,8 if i==0 else -14),textcoords='offset points',ha='center',color=c,fontsize=10)
ax.set(xticks=x,xticklabels=['Regular','Swash','Flume\nfluctuations'],ylim=(0,110),xlim=(-.32,2.32),ylabel='Activity opportunity (%)');ax.legend(frameon=False,loc='lower left');label(ax,'A  Variable forcing amplifies the gap')
ax=fig.add_subplot(gs[1,0]);xm=np.arange(3);w=.32
for i,(r,c,l) in enumerate(zip(contr,[green,navy],['Swash','Flume fluctuations'])):
 vals=np.asarray(r[5][:3]);ci=np.array(r[7][:3]);xx=xm+(i-.5)*w
 ax.bar(xx,vals,width=w,color=c,label=l,alpha=.88);err(ax,xx,vals,ci[:,0],ci[:,1],fmt='none',ecolor=navy,capsize=3,lw=1)
ax.axhline(0,color=grey,lw=.8);ax.set(xticks=xm,xticklabels=['Net increase','Velocity\ndistribution','Temporal\norder'],ylabel='Change in flexible advantage (pp)');ax.legend(frameon=False,fontsize=9);label(ax,'B  Velocity extremes vs temporal order')
ax=fig.add_subplot(gs[1,1]);x=np.arange(3);w=.32
# Common 91-template strict set: archived v592 paired gaps (SI S2).
for i,(v,col,lab) in enumerate([(arms[:,0]-arms[:,1],navy,'All 178'),([17.17,52.72,52.37],green,'Strict 91')]):
 xx=x+(i-.5)*w;ax.bar(xx,v,width=w,color=col,label=lab)
 for z,y in zip(xx,v):ax.text(z,y+1.1,f'{y:.1f}',ha='center',fontsize=9,color=col)
ax.set(xticks=x,xticklabels=['Regular','Swash','Flume'],ylabel='Flexible advantage (pp)',ylim=(0,75))
ax.legend(frameon=False,fontsize=9,loc='upper left');label(ax,'C  Gap persists after screening')
finish(fig,2)
# Fig. 3 — paired functional gain and conditional dependence on diet-mechanics pairing.
d634=load('interaction634/diet_summary634.json')['records']
def diet(sub,fr):return next(r for r in d634 if r['subset']==sub and r['forcing']==fr)
strong=diet('all',3);clean=diet('clean',3)
fig,axs=plt.subplots(2,2,figsize=(10.9,8.3),layout='constrained')
ax=axs[0,0];x=np.arange(4);width=.32;v=np.asarray([diet('all',f)['observed'] for f in range(4)])
for k,(c,l) in enumerate([(green,'Epiphyte removal'),(brown,'Live eelgrass consumption')]):
 ax.bar(x+(k-.5)*width,v[:,k],width=width,color=c,label=l)
ax.set(xticks=x,xticklabels=['Ref.\nwaves','Ref. waves\n+ current','1.5×\nwaves','1.5× waves\n+ current'],ylabel='Flexible − stiff gain (pp)',ylim=(0,8.1))
ax.legend(frameon=False,fontsize=9,loc='upper left');label(ax,'A  Current and waves alter both pathways')
ax.text(3,6.7,'6.46 / 6.42',fontsize=9.2,ha='center',color=navy)
ax=axs[0,1];ys=[3,2,1,0]
for rec,y in zip([strong,clean],ys[:2]):
 lo,hi=rec['exact_min']['difference'],rec['exact_max']['difference']
 q=rec['permutation_difference_quantile'];ax.hlines(y,lo,hi,color=navy,lw=1.4);ax.plot([lo,hi],[y,y],'|',color=navy,ms=8)
 ax.hlines(y,q[0],q[2],color=green,lw=4.8);ax.scatter(rec['observed_difference'],y,marker='D',s=28,c=brown,zorder=4)
for rec,y in zip([strong,clean],ys[2:]):
 lo,hi=rec['assumption_exact_difference_extrema_range'];ax.hlines(y,lo,hi,color=navy,lw=1.4);ax.plot([lo,hi],[y,y],'|',color=navy,ms=8)
ax.axvline(0,lw=.9,color=grey,ls='--');ax.set(yticks=ys,yticklabels=['178: mean profile','81: mean profile','178: across settings','81: across settings'],xlabel='Epiphyte − tissue gain (pp)',ylim=(-.75,3.7),xlim=(-23,17));label(ax,'B  Averaging conceals possible bias')
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([0],[0],c=navy,lw=1.4,label='Exact extrema'),Line2D([0],[0],c=green,lw=4.5,label='Reassignment 95%'),Line2D([0],[0],marker='D',c=brown,lw=0,label='Observed pairing')],frameon=False,fontsize=8,ncol=1,loc='upper left',bbox_to_anchor=(0,1))
ax=axs[1,0]
for b in strong['size_association_bins']:
 lo,hi=b['size_diff_range_mm'];ql,med,qh=b['difference_quantile'];x=(lo+hi)/2
 ax.hlines(med,lo,hi,color=grey,lw=1.0);ax.errorbar(x,med,yerr=[[med-ql],[qh-med]],fmt='o',color=green,capsize=3,lw=1.6)
ax.scatter(strong['size_difference_observed_mm'],strong['observed_difference'],marker='D',color=brown,s=40,label='Observed pairing',zorder=4)
ax.axhline(0,color=grey,ls='--',lw=.9);ax.set(xlabel='Epiphyte − tissue weighted length (mm)',ylabel='Epiphyte − tissue gain (pp)',ylim=(-1.2,1.5))
ax.text(.03,.95,'Reassignment r = 0.61',transform=ax.transAxes,va='top',color=navy,fontsize=9.5);ax.legend(frameon=False,loc='lower right',fontsize=9);label(ax,'C  Body-size alignment shifts role bias')
ax=axs[1,1]
names=['BB','OR','SD','WA'];xx=np.arange(8,dtype=float);xx[4:]+=.8
for k,(c,l) in enumerate([(green,'Epiphyte'),(brown,'Tissue')]):
 v=[diet(r,f)['observed'][k] for f in (2,3) for r in names]
 ax.scatter(xx+(k-.5)*.18,v,color=c,s=35,marker='o' if k==0 else 's',label=l,zorder=3)
for i,(f,r) in enumerate((f,r) for f in (2,3) for r in names):
 v=diet(r,f)['observed'];ax.plot([xx[i]-.09,xx[i]+.09],v,color=grey,lw=1)
ax.axhline(0,color=grey,ls='--',lw=.9);ax.axvline(3.9,color='#d2d8da',lw=1)
ax.text(1.5,8.1,'1.5× waves',ha='center',fontsize=9);ax.text(6.3,8.1,'1.5× + current',ha='center',fontsize=9)
ax.set(xticks=xx,xticklabels=names*2,ylabel='Flexible − stiff gain (pp)',ylim=(-3.7,9.0));ax.legend(frameon=False,fontsize=8.5,loc='lower right');label(ax,'D  Regional forcing changes gain direction')
finish(fig,3)
# Fig. 4 parallel empirical pathways (no pooled effect size).
sw=load('switch490.json');rec=next(x for x in sw['488'] if x[0]=='epi');d=rec[2]
names=sorted(d['+']);r=np.array([np.exp(np.mean([2*np.arctanh(d[k][n]) for k in ('+','-')])) for n in names]);order=np.argsort(r)
fig,axs=plt.subplots(1,2,figsize=(9.6,4.8),gridspec_kw={'width_ratios':[1.4,1]},layout='constrained');ax=axs[0]
ax.axvline(1,color=grey,lw=1);ax.scatter(r[order],np.arange(len(r)),s=36,c=np.where(r[order]<1,green,brown));ax.set(yticks=np.arange(len(r)),yticklabels=np.array(names)[order],xlabel='Chlorophyll ratio (access / deterrence)',xscale='log');ax.axvline(np.exp(np.log(r).mean()),color=green,ls='--',lw=1.4);label(ax,'A  Grazer access reduces epiphytes');ax.set_xticks([.2,.3,.5,.75,1,1.3]);ax.set_xticklabels(['0.2','0.3','0.5','0.75','1.0','1.3']);ax.text(.02,.97,'12 of 15 sites lower; ratio = 0.784',transform=ax.transAxes,va='top',color=navy,fontsize=9)
ax=axs[1];ax.bar([0,1],[-47,-28],color=[green,brown],width=.57);ax.axhline(0,color=grey,lw=.8);ax.set(xticks=[0,1],xticklabels=['Epiphytes per\nplant mass','Eelgrass\nmass'],ylabel='Approx. change vs control (%)',ylim=(-60,5));label(ax,'B  A consumer can also damage its host');ax.text(.5,-53,'First 15 days',ha='center',fontsize=10,color=grey);ax.text(0,-44,'−47%',ha='center',va='bottom',color='white',fontweight='bold');ax.text(1,-25,'−28%',ha='center',va='bottom',color='white',fontweight='bold')
finish(fig,4)
# Fig. 5 size-resolved gain and joint bootstrap uncertainty.
s=load('size632.json');l=np.array(s['sizes']);curve=s['curve'];u=load('interaction634/size_uncertainty634.json')['records']
def size(sub,f):return next(r for r in u if r['subset']==sub and r['forcing']==f)
fig,axs=plt.subplots(2,2,figsize=(10.7,7.7),layout='constrained');ax=axs[0,0]
ax.plot(l,curve['dry'],color=navy,lw=2);ax.fill_between(l,curve['lo'],curve['hi'],color=grey,alpha=.22);ax.scatter([r['size'] for r in s['groups']],[r['raw_dry'] for r in s['groups']],color=navy,marker='D',s=28,label='Observed quartile mean');ax.set(xlabel='A. valida length (mm)',ylabel='Dry mass loss (mg/day)');ax.legend(frameon=False,fontsize=9);label(ax,'A  Larger consumers eat more')
ax=axs[0,1]
for sc,col,name in [(2,green,'Flexible'),(3,brown,'Stiff')]:
 row=next(r for r in s['scenarios'] if r['subset']=='all' and r['metric']=='cumulative' and r['scenario']==sc)
 ax.plot(l,row['holding'],color=col,marker='o',ms=3,lw=2,label=name)
ax.set(xlabel='A. valida length (mm)',ylabel='Mean retained opportunity',ylim=(.48,.76));ax.legend(frameon=False,fontsize=9);label(ax,'B  Flexibility recovers more opportunity')
ax=axs[1,0]
for sub,co,shift,name in [('all',navy,-.06,'178 templates'),('clean',green,.06,'81 clean templates')]:
 rec=size(sub,1);v=np.asarray(rec['point_adjusted']);x=np.arange(1,5)+shift
 ax.plot(x,v,'-o',color=co,lw=1.8,ms=5,label=name)
 for j,k in [(0,'q1'),(3,'q4')]:
  ql,_,qh=rec['joint'][k];ax.errorbar(x[j],v[j],yerr=[[v[j]-ql],[qh-v[j]]],fmt='none',color=co,capsize=3,lw=1.3)
ax.set(xticks=[1,2,3,4],xlabel='Measured length quartile',ylabel='Intake-weighted gain',ylim=(0,.086));ax.axhline(0,color=grey,lw=.8)
ax.legend(frameon=False,loc='upper left',fontsize=9);label(ax,'C  Largest consumers gain more')
ax.text(.02,.76,'Q4 / Q1: 1.69 [1.39, 2.07]\nClean: 1.78 [1.46, 2.19]',transform=ax.transAxes,fontsize=8.8,color=navy,va='top')
ax=axs[1,1];names=[('all',1,'Strong: 178'),('clean',1,'Strong: 81'),('all',0,'Reference: 178'),('clean',0,'Reference: 81')]
for y,(sub,f,n) in zip([3,2,1,0],names):
 rec=size(sub,f);v=rec['point_adjusted'][3]-rec['point_adjusted'][0];lo,_,hi=rec['joint']['difference_q4_minus_q1'];co=navy if sub=='all' else green
 ax.errorbar(v,y,xerr=[[v-lo],[hi-v]],fmt='o',color=co,lw=1.5,capsize=3,ms=5)
 ax.text(.044,y,f"{rec['settings_q4_gt_q1']}/36",va='center',ha='left',fontsize=9,color=co)
ax.axvline(0,color=grey,ls='--',lw=.9);ax.set(yticks=[3,2,1,0],yticklabels=[x[2] for x in names],xlabel='Q4 − Q1 intake-weighted gain',xlim=(-.006,.054),ylim=(-.65,3.65))
ax.text(.044,3.45,'Settings',fontsize=8.5,color=grey);label(ax,'D  Size advantage depends on forcing')
finish(fig,5)
# Fig. S9: independent natural size composition, preserving v633 empirical data.
fig,axs=plt.subplots(1,2,figsize=(10.2,4.1),layout='constrained')
ax=axs[0];s28=load('size628.json')[0]['log'];species=['Ampithoe longimana','Caprella penantis','Cymadusa compta','Elasmopus levis','Gammarus mucronatus']
short=['A. longimana','C. penantis','C. compta','E. levis','G. mucronatus']
rows=[np.array(json.loads(next(r.split(' grass ',1)[1] for r in s28 if r.startswith('full '+sp+' grass ')))) for sp in species]
for i,(a,n) in enumerate(zip(rows,short)):ax.plot(np.arange(4)+1,a[:4,0],'-o',ms=3,label=n,alpha=.8)
ax.axhline(0,color=grey,lw=.8);ax.set(xticks=[1,2,3,4],xlabel='Species-relative sieve rank quartile',ylabel='Share slope (pp / grass doubling)');ax.plot(np.arange(4)+1,np.mean([a[:4,0] for a in rows],axis=0),'--o',color=navy,lw=2.4,ms=4,label='Mean');label(ax,'A  Chesapeake size composition');ax.legend(frameon=False,fontsize=8,ncol=2)
ax=axs[1];s29=load('size629.json')['log'];a=np.array(json.loads(next(r.split('five ',1)[1] for r in s29 if r.startswith('full external five '))))
i=[4,5,6,7];xx=np.arange(len(i));err(ax,xx,a[i,0],a[i,1],a[i,2],fmt='o',color=navy,capsize=3)
ax.axhline(0,color=grey,lw=.8);ax.set(xticks=xx,xticklabels=['Middle','Tails','Middle −\ntails','Total'],ylabel='Log₂(1 + count) slope');label(ax,'B  Chesapeake count response')
finish(fig,'S9')
