"""Rebuild v637 manuscript figures from frozen v592/601, v632 and v634 summaries.
Run from eelgrass-mechanics: python paper/figures_interaction.py
Scientific schematics in Figure 1 are illustrative, not simulation outputs.
"""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Ellipse, Arc
from matplotlib.lines import Line2D
R=Path('results'); P=Path('paper'); F=P/'submission'/'figures'; F.mkdir(parents=True,exist_ok=True)
def load(name):return json.loads((R/name).read_text())
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.titlesize':12,'axes.labelsize':11,'svg.fonttype':'none','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':160,'savefig.facecolor':'white'})
green='#19736a'; brown='#b85a40'; navy='#29435b'; grey='#71808b'; gold='#bc9451'; pale='#e3efec'
def finish(fig,n):
 fig.savefig(P/f'interaction_fig{n}.svg',bbox_inches='tight',pad_inches=.12)
 fig.savefig(P/f'interaction_fig{n}.png',bbox_inches='tight',pad_inches=.12)
 fig.savefig(F/f'Figure_{n}.pdf',bbox_inches='tight',pad_inches=.12)
 plt.close(fig)
def label(ax,s):ax.set_title(s,loc='left',fontweight='bold')
def err(ax,x,y,lo,hi,**kw):ax.errorbar(x,y,yerr=[np.asarray(y)-np.asarray(lo),np.asarray(hi)-np.asarray(y)],**kw)
def schematic(ax,xlim,ylim):
 ax.set(xlim=xlim,ylim=ylim);ax.axis('off')
def box(ax,x,y,w,h,s,fc,ec=navy,fs=11):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.04,rounding_size=.12',facecolor=fc,edgecolor=ec,lw=1.1))
 ax.text(x+w/2,y+h/2,s,ha='center',va='center',fontsize=fs,color=navy)
def arrow(ax,x,y,u,v,col=navy,ls='-'):
 ax.add_patch(FancyArrowPatch((x,y),(u,v),arrowstyle='-|>',mutation_scale=13,lw=1.4,color=col,linestyle=ls))
# Fig. 1 — schematic: physical engineering to ecological functions.
fig=plt.figure(figsize=(11.2,7.0),layout='constrained'); gs=fig.add_gridspec(2,2,height_ratios=[1.15,1])
ax=fig.add_subplot(gs[0,0]);schematic(ax,(0,10),(0,6));label(ax,'A  Substrate response under matched forcing')
ax.plot([.4,9.6],[.8,.8],color=grey,lw=2)
for x0 in [1.65,5.9]:
 for y in [1.6,3.0,4.4]:arrow(ax,x0-1.1,y,x0-.25,y,grey)
t=np.linspace(0,1,100)
# equal illustrative arc length; curved, inextensible centreline through integrated angle.
ang=1.38*t
ds=4.15/(len(t)-1)
fx=5.9+np.r_[0,np.cumsum(np.sin((ang[1:]+ang[:-1])/2))*ds]
fy=.8+np.r_[0,np.cumsum(np.cos((ang[1:]+ang[:-1])/2))*ds]
ax.plot([1.65,1.65],[.8,4.95],color=brown,lw=8,solid_capstyle='round')
ax.plot(fx,fy,color=green,lw=8,solid_capstyle='round')
for x,y,rot in [(1.65,3.1,90),(fx[64],fy[64],90-np.degrees(ang[64]))]:
 ax.add_patch(Ellipse((x+.23,y),.68,.31,angle=rot,facecolor=gold,edgecolor=navy,lw=1,zorder=3))
ax.text(1.65,.27,'Rigid blade',ha='center',color=brown,fontweight='bold')
ax.text(7.1,.27,'Flexible blade',ha='center',color=green,fontweight='bold')
ax.text(5.0,5.55,'Same geometry and imposed flow',ha='center',color=grey,fontsize=10)
ax.annotate('Local loading at\nthe consumer',xy=(fx[64]+.25,fy[64]),xytext=(8.2,4.9),ha='center',fontsize=10,color=navy,arrowprops={'arrowstyle':'->','color':navy})
ax=fig.add_subplot(gs[0,1]);schematic(ax,(0,10),(0,6));label(ax,'B  From local load to opportunity')
ax.plot([.65,5.1],[2.35,2.35],color=green,lw=9,solid_capstyle='round')
ax.add_patch(Ellipse((2.95,3.0),2.15,.85,angle=0,facecolor=gold,edgecolor=navy,lw=1.2))
for xx in [2.28,3.62]:ax.plot([xx,xx],[2.37,2.68],color=navy,lw=2.2)
arrow(ax,2.95,3.35,4.85,3.35,navy);ax.text(4.0,3.70,'Drag',ha='center',color=navy)
ax.add_patch(FancyArrowPatch((2.05,3.15),(2.65,4.05),connectionstyle='arc3,rad=-.6',arrowstyle='-|>',color=navy,mutation_scale=12,lw=1.3));ax.text(1.6,4.20,'Torque',ha='center',color=navy)
ax.annotate('',xy=(3.62,1.83),xytext=(2.28,1.83),arrowprops={'arrowstyle':'<->','color':grey})
ax.text(2.95,1.5,'Support span',ha='center',fontsize=10,color=grey)
box(ax,5.6,3.75,4.1,1.0,'Load vs assumed grip\n(size and support)', '#e9f1f4',fs=10.5)
box(ax,5.6,1.65,4.1,1.08,'Retained activity\nopportunity',pale,fs=11)
arrow(ax,5.0,3.4,5.6,4.05);arrow(ax,7.65,3.75,7.65,2.73)
ax.text(7.65,.92,'Retention + low-load window',ha='center',fontsize=10,color=grey)
ax=fig.add_subplot(gs[1,:]);schematic(ax,(0,16),(0,4.8));label(ax,'C  Substrate mechanics and consumer traits jointly allocate potential feeding')
box(ax,.35,2.65,3.45,1.05,'Mechanical gain\nfrom blade flexibility',pale)
box(ax,.35,.76,3.45,1.05,'Feeding capacity\n(size and resource use)','#f4f0e8')
box(ax,5.15,1.71,3.65,1.08,'Intake-weighted\nopportunity','#e9f1f4')
arrow(ax,3.8,3.18,5.15,2.48);arrow(ax,3.8,1.30,5.15,2.04)
box(ax,10.45,2.85,5.2,1.03,'Remove host competitors\n(e.g. epiphytes)','#e2f1e9',green)
box(ax,10.45,.61,5.2,1.03,'Consume host tissue\n(e.g. eelgrass)','#f8e8df',brown)
arrow(ax,8.8,2.38,10.45,3.37,green);arrow(ax,8.8,2.10,10.45,1.13,brown)
ax.text(13.05,4.16,'Potential benefit',ha='center',color=green,fontweight='bold')
ax.text(13.05,.26,'Potential cost',ha='center',color=brown,fontweight='bold')
ax.text(7.0,.58,'Resource-specific weights\nallocate shared or unequal gains',ha='center',va='center',fontsize=10,color=grey)
finish(fig,1)

# Fig. 2 — matched forcing isolates physical buffering.
matched=load('matched601.json')['601']['rows']; arms=np.array([next(r[3][:3] for r in matched if r[:3]==['arm',cl,arm]) for cl,arm in [(1,0),(1,3),(2,3)]])
contr=[next(r for r in matched if r[:4]==['contrast',cl,'pooled','all']) for cl in (1,2)]
fig,axs=plt.subplots(1,2,figsize=(10.2,4.5),layout='constrained');ax=axs[0];x=np.arange(3)
ax.fill_between(x,arms[:,0],arms[:,1],color=grey,alpha=.13)
for i,(c,l) in enumerate([(green,'Flexible'),(brown,'Rigid')]):
 ax.plot(x,arms[:,i],'-o',lw=2.2,label=l,color=c)
ax.set(xticks=x,xticklabels=['Regular','Swash','Flume\nfluctuations'],ylim=(0,108),xlim=(-.2,2.2),ylabel='Activity opportunity (%)')
ax.text(.08,81,'Gap 33 pp',color=navy,fontsize=10);ax.text(1.14,57,'Gap 61 pp',color=navy,fontsize=10)
ax.legend(frameon=False,loc='lower left');label(ax,'A  Flexibility buffers variable flow')
ax=axs[1];xm=np.arange(3);w=.32
for i,(r,c,l) in enumerate(zip(contr,[green,navy],['Swash','Flume fluctuations'])):
 vals=np.asarray(r[5][:3]);ci=np.array(r[7][:3]);xx=xm+(i-.5)*w
 ax.bar(xx,vals,width=w,color=c,label=l,alpha=.88);err(ax,xx,vals,ci[:,0],ci[:,1],fmt='none',ecolor=navy,capsize=3,lw=1)
ax.axhline(0,color=grey,lw=.8);ax.set(xticks=xm,xticklabels=['Net increase','Velocity\ndistribution','Temporal\norder'],ylabel='Change in flexible advantage (pp)');ax.legend(frameon=False,fontsize=9,loc='upper right');label(ax,'B  Velocity distribution drives the gain')
finish(fig,2)

# Fig. 3 — size: mechanical recovery × measured intake.
s=load('size632.json');l=np.array(s['sizes']);curve=s['curve'];u=load('interaction634/size_uncertainty634.json')['records']
def size(sub,f):return next(r for r in u if r['subset']==sub and r['forcing']==f)
fig=plt.figure(figsize=(10.1,7.25),layout='constrained');gs=fig.add_gridspec(2,2,height_ratios=[1,1])
ax=fig.add_subplot(gs[0,0]);hs=[]
for sc,col,name in [(2,green,'Flexible'),(3,brown,'Stiff')]:
 row=next(r for r in s['scenarios'] if r['subset']=='all' and r['metric']=='cumulative' and r['scenario']==sc)
 h=np.array(row['holding']);hs.append(h)
 ax.plot(l,h,color=col,marker='o',ms=3,lw=2,label=name)
ax.fill_between(l,hs[0],hs[1],color=grey,alpha=.18)
ax.set(xlabel='A. valida length (mm)',ylabel='Cumulative retained opportunity',ylim=(.48,.76))
ax.legend(frameon=False,fontsize=9);label(ax,'A  Larger bodies recover more opportunity')
ax=fig.add_subplot(gs[0,1]);ax.plot(l,curve['dry'],color=navy,lw=2)
ax.fill_between(l,curve['lo'],curve['hi'],color=grey,alpha=.22)
ax.scatter([r['size'] for r in s['groups']],[r['raw_dry'] for r in s['groups']],color=navy,marker='D',s=28,label='Observed quartile mean')
ax.set(xlabel='A. valida length (mm)',ylabel='Dry mass loss (mg/day)');ax.legend(frameon=False,fontsize=9);label(ax,'B  Larger consumers eat more')
ax=fig.add_subplot(gs[1,:]);rec=size('all',1);v=np.asarray(rec['point_adjusted']);x=np.arange(1,5)
ax.plot(x,v,'-o',color=navy,lw=2.2,ms=6)
for j,k in [(0,'q1'),(3,'q4')]:
 ql,_,qh=rec['joint'][k];ax.errorbar(x[j],v[j],yerr=[[v[j]-ql],[qh-v[j]]],fmt='none',color=navy,capsize=4,lw=1.5)
ax.set(xticks=x,xticklabels=['Q1 (smallest)','Q2','Q3','Q4 (largest)'],xlabel='Measured length quartile',ylabel='Intake-weighted gain',ylim=(0,.087),xlim=(.6,4.4));ax.axhline(0,color=grey,lw=.8)
ax.text(.025,.94,'Largest / smallest gain: 1.69 [1.39, 2.07]',transform=ax.transAxes,color=navy,fontsize=10,va='top')
label(ax,'C  Mechanical recovery and intake compound')
finish(fig,3)

# Fig. 4 — trophic allocation under different gain profiles.
d634=load('interaction634/diet_summary634.json')['records']
def diet(sub,fr):return next(r for r in d634 if r['subset']==sub and r['forcing']==fr)
strong=diet('all',3);clean=diet('clean',3)
fig=plt.figure(figsize=(10.5,7.35),layout='constrained');gs=fig.add_gridspec(2,2,height_ratios=[1,1.04])
ax=fig.add_subplot(gs[0,:]);x=np.arange(4);width=.31;v=np.asarray([diet('all',f)['observed'] for f in range(4)])
for k,(c,ll) in enumerate([(green,'Epiphyte removal'),(brown,'Live-tissue consumption')]):
 ax.bar(x+(k-.5)*width,v[:,k],width=width,color=c,label=ll)
ax.set(xticks=x,xticklabels=['Reference waves','Reference waves\n+ current','1.5× waves','1.5× waves\n+ current'],ylabel='Flexible − stiff gain (pp)',ylim=(0,8.15))
ax.legend(frameon=False,loc='upper left');label(ax,'A  The same physical protection can amplify both pathways')
ax=fig.add_subplot(gs[1,0])
for y,(lo,hi) in [(1,(strong['exact_min']['difference'],strong['exact_max']['difference'])),(0,strong['assumption_exact_difference_extrema_range'])]:
 ax.hlines(y,lo,hi,color=navy,lw=1.7);ax.plot([lo,hi],[y,y],'|',color=navy,ms=10)
q=strong['permutation_difference_quantile'];ax.hlines(1,q[0],q[2],color=green,lw=5);ax.scatter(strong['observed_difference'],1,marker='D',s=40,c=brown,zorder=4)
ax.axvline(0,lw=.9,color=grey,ls='--')
ax.set(yticks=[1,0],yticklabels=['Mean profile','Across settings'],xlabel='Epiphyte − tissue gain (pp)',ylim=(-.45,1.84),xlim=(-11,8))
ax.legend(handles=[Line2D([0],[0],c=navy,lw=1.7,label='Exact extrema'),Line2D([0],[0],c=green,lw=5,label='Reassignment 95%'),Line2D([0],[0],marker='D',c=brown,lw=0,label='Observed pairing')],frameon=False,fontsize=8,loc='upper left')
label(ax,'B  Heterogeneous gains allow more bias')
ax=fig.add_subplot(gs[1,1])
for b in strong['size_association_bins']:
 lo,hi=b['size_diff_range_mm'];ql,med,qh=b['difference_quantile'];xx=(lo+hi)/2
 ax.hlines(med,lo,hi,color=grey,lw=1.0);ax.errorbar(xx,med,yerr=[[med-ql],[qh-med]],fmt='o',color=green,capsize=3,lw=1.6)
ax.scatter(strong['size_difference_observed_mm'],strong['observed_difference'],marker='D',color=brown,s=40,label='Observed pairing',zorder=4)
ax.axhline(0,color=grey,ls='--',lw=.9);ax.set(xlabel='Epiphyte − tissue weighted length (mm)',ylabel='Epiphyte − tissue gain (pp)',ylim=(-1.2,1.5))
ax.legend(frameon=False,loc='lower right',fontsize=9);label(ax,'C  Diet–size alignment shifts the balance')
finish(fig,4)

# Fig. 5 — distinct empirical pathways, without pooling incompatible outcomes.
sw=load('switch490.json');rec=next(x for x in sw['488'] if x[0]=='epi');d=rec[2]
names=sorted(d['+']);r=np.array([np.exp(np.mean([2*np.arctanh(d[k][n]) for k in ('+','-')])) for n in names]);order=np.argsort(r)
fig,axs=plt.subplots(1,2,figsize=(10.2,5.0),gridspec_kw={'width_ratios':[1.4,1]},layout='constrained');ax=axs[0]
ax.axvline(1,color=grey,lw=1);ax.scatter(r[order],np.arange(len(r)),s=38,c=np.where(r[order]<1,green,brown))
ax.set(yticks=np.arange(len(r)),yticklabels=np.array(names)[order],xlabel='Chlorophyll ratio (access / deterrence)',xscale='log')
ax.axvline(np.exp(np.log(r).mean()),color=green,ls='--',lw=1.5);label(ax,'A  Grazer access reduces epiphytes')
ax.set_xticks([.2,.3,.5,.75,1,1.3]);ax.set_xticklabels(['0.2','0.3','0.5','0.75','1.0','1.3'])
ax.text(.03,.97,'15 sites: mean 21.6% lower',transform=ax.transAxes,va='top',color=green,fontsize=10)
ax=axs[1];ax.bar([0,1],[-47,-28],color=[green,brown],width=.57);ax.axhline(0,color=grey,lw=.8)
ax.set(xticks=[0,1],xticklabels=['Epiphytes per\nplant mass','Eelgrass\nmass'],ylabel='Approx. change vs control (%)',ylim=(-60,5))
label(ax,'B  One consumer reduces both resources')
ax.text(.5,-54,'First 15 days',ha='center',fontsize=10,color=grey)
ax.text(0,-44,'−47%',ha='center',va='bottom',color='white',fontweight='bold');ax.text(1,-25,'−28%',ha='center',va='bottom',color='white',fontweight='bold')
finish(fig,5)

# Fig. S9 — independent natural size composition.
fig,axs=plt.subplots(1,2,figsize=(10.2,4.1),layout='constrained')
ax=axs[0];s28=load('size628.json')[0]['log'];species=['Ampithoe longimana','Caprella penantis','Cymadusa compta','Elasmopus levis','Gammarus mucronatus']
short=['A. longimana','C. penantis','C. compta','E. levis','G. mucronatus']
rows=[np.array(json.loads(next(r.split(' grass ',1)[1] for r in s28 if r.startswith('full '+sp+' grass ')))) for sp in species]
for i,(a,n) in enumerate(zip(rows,short)):ax.plot(np.arange(4)+1,a[:4,0],'-o',ms=3,label=n,alpha=.8)
ax.axhline(0,color=grey,lw=.8);ax.set(xticks=[1,2,3,4],xlabel='Species-relative sieve rank quartile',ylabel='Share slope (pp / grass doubling)')
ax.plot(np.arange(4)+1,np.mean([a[:4,0] for a in rows],axis=0),'--o',color=navy,lw=2.4,ms=4,label='Mean');label(ax,'A  Chesapeake size composition');ax.legend(frameon=False,fontsize=8,ncol=2)
ax=axs[1];s29=load('size629.json')['log'];a=np.array(json.loads(next(r.split('five ',1)[1] for r in s29 if r.startswith('full external five '))))
i=[4,5,6,7];xx=np.arange(len(i));err(ax,xx,a[i,0],a[i,1],a[i,2],fmt='o',color=navy,capsize=3)
ax.axhline(0,color=grey,lw=.8);ax.set(xticks=xx,xticklabels=['Middle','Tails','Middle −\ntails','Total'],ylabel='Log₂(1 + count) slope');label(ax,'B  Chesapeake count response')
finish(fig,'S9')

# Fig. S10 — diagnostics relocated from main figures.
fig=plt.figure(figsize=(10.7,7.45),layout='constrained');gs=fig.add_gridspec(2,2,height_ratios=[1,1])
ax=fig.add_subplot(gs[0,0]);x=np.arange(3);w=.32
for i,(v,col,lab) in enumerate([(arms[:,0]-arms[:,1],navy,'All 178'),([17.17,52.72,52.37],green,'Strict 91')]):
 xx=x+(i-.5)*w;ax.bar(xx,v,width=w,color=col,label=lab)
 for z,y in zip(xx,v):ax.text(z,y+1.1,f'{y:.1f}',ha='center',fontsize=9,color=col)
ax.set(xticks=x,xticklabels=['Regular','Swash','Flume'],ylabel='Flexible advantage (pp)',ylim=(0,75))
ax.legend(frameon=False,fontsize=9,loc='upper left');label(ax,'A  Waveform contrast after screening')
ax=fig.add_subplot(gs[0,1]);nms=[('all',1,'Strong: 178'),('clean',1,'Strong: 81'),('all',0,'Reference: 178'),('clean',0,'Reference: 81')]
for y,(sub,f,n) in zip([3,2,1,0],nms):
 rec=size(sub,f);v=rec['point_adjusted'][3]-rec['point_adjusted'][0];lo,_,hi=rec['joint']['difference_q4_minus_q1'];co=navy if sub=='all' else green
 ax.errorbar(v,y,xerr=[[v-lo],[hi-v]],fmt='o',color=co,lw=1.5,capsize=3,ms=5)
 ax.text(.044,y,f"{rec['settings_q4_gt_q1']}/36",va='center',ha='left',fontsize=9,color=co)
ax.axvline(0,color=grey,ls='--',lw=.9);ax.set(yticks=[3,2,1,0],yticklabels=[x[2] for x in nms],xlabel='Q4 − Q1 intake-weighted gain',xlim=(-.006,.055),ylim=(-.65,3.65))
ax.text(.044,3.45,'Settings',fontsize=8.5,color=grey);label(ax,'B  Size advantage depends on forcing')
ax=fig.add_subplot(gs[1,:]);nms=['BB','OR','SD','WA'];xx=np.arange(8,dtype=float);xx[4:]+=.8
for k,(c,ll) in enumerate([(green,'Epiphyte'),(brown,'Tissue')]):
 vs=[diet(r,f)['observed'][k] for f in (2,3) for r in nms]
 ax.scatter(xx+(k-.5)*.18,vs,color=c,s=41,marker='o' if k==0 else 's',label=ll,zorder=3)
for i,(f,r) in enumerate((f,r) for f in (2,3) for r in nms):
 v=diet(r,f)['observed'];ax.plot([xx[i]-.09,xx[i]+.09],v,color=grey,lw=1)
ax.axhline(0,color=grey,ls='--',lw=.9);ax.axvline(3.9,color='#d2d8da',lw=1)
ax.text(1.5,8.1,'1.5× waves',ha='center',fontsize=10,color=navy);ax.text(6.3,8.1,'1.5× + current',ha='center',fontsize=10,color=navy)
ax.set(xticks=xx,xticklabels=nms*2,ylabel='Flexible − stiff gain (pp)',ylim=(-3.7,9.0))
ax.legend(frameon=False,fontsize=9,loc='lower right');label(ax,'C  Regional forcing changes gain direction')
finish(fig,'S10')
