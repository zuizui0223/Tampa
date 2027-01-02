"""Join a source-locked feeding experiment to paired size-mechanics curves."""
import hashlib,io,json
from pathlib import Path
import numpy as np,pandas as pd, requests
from scipy.stats import t
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
out=Path('out632');out.mkdir(exist_ok=True)
def emit(*x):print('R632',json.dumps(x,allow_nan=False),flush=True)
r=requests.get('https://ndownloader.figshare.com/files/10270155',timeout=60);r.raise_for_status()
assert hashlib.sha256(r.content).hexdigest()=='31e073a6da5e064f7c4aaa7066117dee66c010d749e0b14829f4a925affb2e8e'
a=pd.read_csv(io.BytesIO(r.content))
b=requests.get('https://erddap.bco-dmo.org/erddap/tabledap/bcodmo_dataset_743755.csv',timeout=60);b.raise_for_status()
b=pd.read_csv(io.BytesIO(b.content),skiprows=[1])
assert len(a)==len(b)==702
for x,y in [('No.Choice_Amphipod_Size_mm','No_Choice_Amphipod_Size_mm'),('mg.wm','mg_wm'),('dm.wm.ratio','dm_wm_ratio')]:
 assert np.allclose(a[x],b[y],equal_nan=True)
assert a.Plant_ID.str.strip().eq(b.Plant_ID.str.strip()).all()
a['prefix']=a.Plant_ID.str.split('_').str[0]
a['length']=a['No.Choice_Amphipod_Size_mm'];a['dry']=a['mg.wm']*a['dm.wm.ratio'];a['initial']=a['No.Choice_Initial_Weight_mg']
d=a.dropna(subset=['dry','length','initial','prefix']).copy()
assert len(d)==664 and d.prefix.nunique()==38
emit('assay',len(a),len(d),int((d.dry<0).sum()),float(d.length.min()),float(d.length.max()),float(d.dry.mean()))
z=[]
for sc in range(4):
 f=[np.load(f'panels/size632-{sc}-{p}/size632.npz') for p in range(4)]
 idx=np.concatenate([v['indices'] for v in f]);order=np.argsort(idx);assert np.array_equal(idx[order],np.arange(178))
 z.append({k:np.concatenate([v[k] for v in f])[order] for k in ['ids','region','site','weekly','single','cumulative','geometry','ok','clean']})
sizes=f[0]['sizes'];grid=f[0]['grid'];region=z[0]['region'];site=z[0]['site']
assert all(np.array_equal(v['ids'],z[0]['ids']) for v in z)
assert all(np.array_equal(v['region'],region) for v in z)
good=np.logical_and.reduce([v['ok'].all(1) for v in z]);clean=good&np.logical_and.reduce([v['clean'] for v in z])
assert good.sum()>140
assert d.length.min()>=sizes[0]-1e-9 and d.length.max()<=sizes[-1]+1e-9
emit('support',int(good.sum()),int(clean.sum()),{r:int((good&(region==r)).sum()) for r in np.unique(region)})
def balanced(x,mask):return np.mean([x[mask&(region==r)].mean(0) for r in np.unique(region[mask])],axis=0)
# Marginal standardized total dry mass, not per-mm rate. Retain all negative control-corrected values.
# Cluster sandwich over source-prefix groups, with quadratic length and log initial algal mass.
L=d.length.to_numpy();y=d.dry.to_numpy();group=pd.factorize(d.prefix)[0];ng=len(np.unique(group))
lc=L-L.mean();mass=np.log(d.initial.to_numpy());mass-=mass.mean()
cat=pd.get_dummies(d.prefix,drop_first=True,dtype=float).to_numpy()
def fit(quad):
 X=np.column_stack([np.ones(len(d)),lc,*( [lc**2] if quad else []),mass,cat])
 beta=np.linalg.lstsq(X,y,rcond=None)[0];res=y-X@beta
 bread=np.linalg.pinv(X.T@X);score=np.stack([X[group==g].T@res[group==g] for g in range(ng)])
 cov=bread@(score.T@score)@bread*ng/(ng-1)*(len(y)-1)/(len(y)-X.shape[1])
 def predict(x):
  x=np.asarray(x)-L.mean()
  xx=np.column_stack([np.ones(len(x)),x,*([x*x] if quad else []),np.zeros(len(x)),np.broadcast_to(cat.mean(0),(len(x),cat.shape[1]))])
  pred=xx@beta;se=np.sqrt(np.maximum(0,np.einsum('ij,jk,ik->i',xx,cov,xx)))
  q=t.ppf(.975,ng-1)
  return pred,pred-q*se,pred+q*se
 q=t.ppf(.975,ng-1);s=np.sqrt(cov[1,1])
 emit('length_fit','quadratic' if quad else 'linear',float(beta[1]),float(beta[1]-q*s),float(beta[1]+q*s),float(np.sqrt(np.mean(res**2))))
 return predict
pred=fit(True);linear=fit(False);p,lo,hi=pred(sizes)
# Pair the observed individuals with their interpolated size-specific opportunity,
# standardizing initial algal mass and prefix in the fitted rate as a second analysis.
quart=pd.qcut(d.length,4,labels=False);d['quartile']=quart+1
fit_rate=pred(L)[0];lin_rate=linear(L)[0]
results={'assay_n':len(a),'complete_n':len(d),'negative_n':int((d.dry<0).sum()),'sizes':sizes.tolist(),'good':int(good.sum()),'clean':int(clean.sum()),'curve':{'dry':p.tolist(),'lo':lo.tolist(),'hi':hi.tolist(),'linear':linear(sizes)[0].tolist()},'groups':[],'scenarios':[],'deltas':[]}
for q in range(1,5):
 m=d.quartile.eq(q).to_numpy();rec={'quartile':q,'n':int(m.sum()),'size':float(L[m].mean()),'raw_dry':float(y[m].mean()),'adjusted_dry':float(fit_rate[m].mean())}
 results['groups'].append(rec);emit('quartile',rec)
def interp(v,values=L):
 return np.stack([np.interp(values,sizes,row) for row in v.reshape(-1,len(sizes))]).reshape(*v.shape[:-1],len(values))
for subset,mask in [('all',good),('clean',clean)]:
 if mask.sum()==0:continue
 for metric in ['single','weekly','cumulative']:
  H=np.stack([balanced(v[metric],mask) for v in z]) # scenario, grip, posture, size
  assert np.isfinite(H).all()
  # geometry feasibility is an independent factor; the main H is conditional on eligible positions
  for sc in range(4):
   h=H[sc].mean((0,1));hh=interp(H[sc])
   geom=balanced(z[sc]['geometry'],mask).mean(0)
   if metric=='cumulative':
    emit('geometry',subset,sc,geom.tolist())
   rec={'subset':subset,'metric':metric,'scenario':sc,'holding':h.tolist(),'holding_min':H[sc].min((0,1)).tolist(),'holding_max':H[sc].max((0,1)).tolist(),'potential':(h*p).tolist(),'quarters':[]}
   for q in range(1,5):
    m=d.quartile.eq(q).to_numpy();h0=hh[:,:,m]
    rec['quarters'].append({'quartile':q,'hold':float(h0.mean()),'raw':float((h0*y[m]).mean()),'adj':float((h0*fit_rate[m]).mean()),'linear':float((h0*lin_rate[m]).mean())})
   results['scenarios'].append(rec);emit('scenario',subset,metric,sc,rec['holding'],rec['quarters'])
  for soft,stiff in [(0,1),(2,3)]:
   delta=H[soft]-H[stiff];individual=interp(delta)
   rec={'subset':subset,'metric':metric,'forcing':soft//2,'delta_hold':delta.mean((0,1)).tolist(),'delta_potential':(delta.mean((0,1))*p).tolist(),
        'overall_hold':float(individual.mean()),'overall_raw':float((individual*y).mean()),'overall_adj':float((individual*fit_rate).mean()),
        'by_grip_raw':(individual*y).mean(2).reshape(-1).tolist(),'by_grip_adj':(individual*fit_rate).mean(2).reshape(-1).tolist(),
        'quarters':[]}
   for q in range(1,5):
    m=d.quartile.eq(q).to_numpy();dif=individual[:,:,m]
    rec['quarters'].append({'quartile':q,'hold_diff':float(dif.mean()),'raw_gain':float((dif*y[m]).mean()),'adjusted_gain':float((dif*fit_rate[m]).mean()),'linear_gain':float((dif*lin_rate[m]).mean())})
   # regional paired consistency, averaged over all observed individuals
   rec['region_raw']={r:float((interp(balanced(z[soft][metric]-z[stiff][metric],mask&(region==r)))*y).mean()) for r in np.unique(region[mask])}
   results['deltas'].append(rec);emit('delta',rec)
# Reproduce original weekly endpoint at 12.5 mm (old species-level scenario once; no calibration).
j=np.where(sizes==12.5)[0][0]
emit('anchor12.5',[float(balanced(v['weekly'],good).mean((0,1))[j]) for v in z])
(out/'size632.json').write_text(json.dumps(results,indent=2,allow_nan=False))
d[['Plant_ID','prefix','length','dry','initial','quartile']].to_csv(out/'assay632.csv',index=False)
fig,ax=plt.subplots(1,3,figsize=(12,3.6),layout='constrained')
ax[0].scatter(L,y,s=6,alpha=.18,color='#697b83',edgecolors='none')
ax[0].plot(sizes,p,color='#254b4f',lw=1.8,label='Adjusted total intake');ax[0].fill_between(sizes,lo,hi,color='#89b2ac',alpha=.35)
ax[0].set(xlabel='Body length (mm)',ylabel='No-choice dry mass loss (mg/day)',title='A  Independent assay')
colors=['#20756d','#b05f40']
for sc,label in [(2,'Flexible'),(3,'Stiff')]:
 v=next(x for x in results['scenarios'] if x['subset']=='all' and x['metric']=='cumulative' and x['scenario']==sc)
 ax[1].plot(sizes,v['holding'],marker='o',ms=3,label=label,color=colors[sc-2])
 ax[2].plot(sizes,v['potential'],marker='o',ms=3,label=label,color=colors[sc-2])
ax[1].set(xlabel='Body length (mm)',ylabel='Mean surviving opportunity index',ylim=(0,1.02),title='B  Mechanical opportunity')
ax[2].set(xlabel='Body length (mm)',ylabel='Intake-weighted opportunity (index)',title='C  Potential function')
ax[1].legend(frameon=False);ax[2].axhline(0,color='#999999',lw=.7)
for v in ax:v.spines[['top','right']].set_visible(False)
fig.savefig(out/'size632.svg',format='svg');plt.close(fig)
