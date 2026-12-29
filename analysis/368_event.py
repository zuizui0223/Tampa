"""Spatial event-history associations. No event-straddling animal sampling assumed."""
from pathlib import Path
src367=Path('analysis/367_field.py').read_text()
exec(src367.split("per=pd.read_csv")[0])
exec("from scipy.special"+src367.split("from scipy.special")[1].split("def cv(")[0])
events=pd.read_csv('data/368/events.csv')
ev=events[events.window=='pre'].sort_values('primary',ascending=False).drop_duplicates(['site','date'])
a=a.join(ev.set_index(['site','date']),on=['site','date'],how='inner',validate='m:1').sort_index()
a['event']=a.site+'_'+a.date
a['season']=a.region+'_'+a.year.astype(str)
a['doy']=pd.to_datetime(a.date).dt.dayofyear
a['upper']=a.tide.eq('U').astype(float)
taxa=V.columns.intersection(T.index[T.builder.notna()])
total=V.loc[a.index,taxa].sum(axis=1)
groups={'Caprella':V.columns.intersection(high),'swimmers':V.columns.intersection(swim)}
for j in taxa:
 if V.loc[a.index,j].gt(0).sum()>=25 and len(j.split())==2 and 'sp.' not in j:groups[j]=[j]
for j,c in groups.items():
 num=V.loc[a.index,c].sum(axis=1)
 a[j+'_count']=np.log1p(num)
 a[j+'_seen']=num.gt(0).astype(float)
 a[j+'_share']=num/total.replace(0,np.nan)
# Undamped small-angle period of the v366 submerged hinged blade at neutral buoyancy.
ei=pd.read_csv('data/365/paired.csv').EI
def period(E,density=1000):
 inertia=(density*a.b*.00028+1000*np.pi*a.b**2/4)*a.L**3/3
 stiffness=4*E/a.L+(1000-density)*9.81*a.b*.00028*a.L**2/2
 return 2*np.pi*np.sqrt(inertia/stiffness)
a['T0']=period(ei.median())
a['ratio']=a.strongT/a.T0
future=events[events.window=='future'].set_index(['site','date','station'])
a=a.join(future[['hs','period','hours','n','peak','q98','age98']].add_prefix('f_'),on=['site','date','station'],how='left')
a['hour_rate']=336*a.hours/a.n
a['f_hour_rate']=336*a.f_hours/a.f_n
a['event_end']=(pd.to_datetime(a.date)-pd.to_timedelta(a.age98,unit='h')).astype(str)
a.loc[a.age98<0,'event_end']=''
a['calm']=a.age98.clip(lower=0)/24
a['close']=np.exp(-.5*(np.log2(a.ratio)/.5)**2)
a['wet']=a.strongT/period(ei.median(),950)
a['soft']=a.strongT/period(ei.quantile(.1))
a['stiff']=a.strongT/period(ei.quantile(.9))
u=a.drop_duplicates('event')
R={'support':{},'models':{},'sensitivity':{},'periods':{},'contrasts':{}}
for pct in [95,98,99]:
 age=u['age'+str(pct)]
 sel=age>=0
 end=pd.to_datetime(u.date[sel])-pd.to_timedelta(age[sel],unit='h')
 R['support'][str(pct)]=dict(events=int(sel.sum()),ends=len(set(zip(u.station[sel],end))),recent=int(sum(sel&(age<=48))),min_hours=float(age[sel].min()))
for c in ['ratio','soft','stiff','wet']:
 R['periods'][c]=dict(median=a[c].median(),near=int(sum(abs(np.log2(a[c]))<=.5)),near_strong=int(sum((abs(np.log2(a[c]))<=.5)&a.hours.gt(0))))
R['support'].update(n=len(a),sites=a.site.nunique(),visits=len(u),regions=u.groupby('region').size().to_dict(),hours_positive=int(sum(u.hours>0)),primary=int(u.primary.sum()),min_gap=int(u.sort_values('date').assign(day=lambda x:pd.to_datetime(x.date)).groupby('site').day.diff().dt.days.min()))
# Compare grouped outcomes using a single multi-response ridge design. Held-out scores weight each meadow equally.
def validation(f,ys,axis='site',freq='ratio',pct=98,tau=3,lead='',pen=5):
 f=f.dropna(subset=ys).copy()
 base=np.column_stack([pd.get_dummies(f.region,dtype=float),f.upper,f.doy,f.pred,np.log(f[['d','L','b']]),np.log1p(1000*f[['m','epiphytes']])])
 wave=np.column_stack([base,np.log(f[lead+'hs']),np.log(f[lead+'period'])])
 hrs=np.log1p(f[lead+'hour_rate'])
 mag=np.log(f[lead+'peak']/f[lead+'q98'])
 age=f[lead+'age'+str(pct)].values
 yes=(age>=0).astype(float)
 recent=yes*np.exp(-np.maximum(age,0)/(24*tau))
 close=np.exp(-.5*(np.log2(f[freq])/.5)**2)
 ex=np.column_stack([wave,hrs,mag])
 designs={'habitat':base,'wave':wave,'duration':np.column_stack([wave,hrs]),'exposure':ex,'pulse':np.column_stack([ex,yes]),'time':np.column_stack([ex,yes,recent])}
 if not lead:
  designs.update(curve=np.column_stack([ex,np.log(f.L)**2,np.log(f.b)**2]),only_close=np.column_stack([ex,close]),only_interaction=np.column_stack([ex,close*hrs]),period=np.column_stack([ex,close,close*hrs]),full=np.column_stack([ex,yes,recent,close,close*hrs]))
 y=f[ys].values
 losses={}
 for name,X in designs.items():
  pred=np.empty_like(y)
  for c in f[axis].unique():
   test=f[axis].values==c;train=~test
   mu=X[train].mean(0);sd=X[train].std(0);sd[sd<1e-8]=1
   z=np.clip((X-mu)/sd,-4,4)
   ym=y[train].mean(0)
   pred[test]=ym+z[test]@np.linalg.solve(z[train].T@z[train]+pen*np.eye(z.shape[1]),z[train].T@(y[train]-ym))
  pred=np.maximum(pred,0)
  for ix,key in enumerate(ys):
   if not key.endswith('_count'):pred[:,ix]=np.minimum(pred[:,ix],1)
  losses[name]=pd.DataFrame((pred-y)**2,index=f.site,columns=ys).groupby(level=0).mean()
 return {key:dict(n=len(f),sites=f.site.nunique(),mse={k:float(v[key].mean()) for k,v in losses.items()},wins={j:int(sum(losses[j][key]+1e-10<losses[i][key])) for i,j in [('wave','duration'),('exposure','pulse'),('pulse','time')]+([] if lead else [('exposure','period')])}) for key in ys}
for axis in ['site','season']:
 R['models'][axis]={}
 for metric in ['count','seen','share']:
  R['models'][axis].update(validation(a,[j+'_'+metric for j in groups],axis))
ys=['Caprella_count','swimmers_count','Ampithoe lacertosa_count','Caprella californica_count','Caprella laeviuscula_count']
for j in ['soft','stiff','wet']:R['sensitivity'][j]=validation(a,ys,freq=j)
for p in [95,99]:R['sensitivity'][str(p)]=validation(a,ys,pct=p)
for d in [1,7]:R['sensitivity']['days'+str(d)]=validation(a,ys,tau=d)
both=a.dropna(subset=['f_hs'])
R['sensitivity']['both']=validation(both,ys)
R['sensitivity']['future']=validation(both,ys,lead='f_')
R['sensitivity']['primary']=validation(a[a.primary==1],ys)
for j in ['Caprella','swimmers']:
 R['sensitivity']['robust_'+j]=validation(a,[j+'_count'],pen=20)
R['event_support_by_year']=u.groupby('season').size().to_dict()
# Same last regional storm, different meadows. Compare anomalies against other years at the same meadow.
for (s,e),g in a[a.n98>0].groupby(['station','event_end']):
 if g.site.nunique()<2:continue
 rows=[]
 for site,t in g.groupby('site'):
  ref=a[(a.site==site)&(a.year!=t.year.iloc[0])]
  if ref.empty:continue
  rows.append(dict(site=site,days=t.calm.iloc[0],**{y:t[y].mean()-ref[y].mean() for y in ys}))
 R['contrasts'][str(s)+' '+e]=sorted(rows,key=lambda x:x['days'])
for g in sorted(a.region.unique()):
 R['sensitivity']['drop_'+g]=validation(a[a.region!=g],ys)
R['sensitivity']['strong_only']=validation(a[a.hours>0],ys)
p=pd.read_csv('data/368/recolonization.csv')
p['rel']=(p.zero_y-p.cleared_y)/(p.zero_y-p.control_y)
R['clearing']=p[['group','day','rel']].to_dict('records')
a[['id','site','date','station','primary','n','hours','extreme','age98','event_end','strongT','T0','ratio','wet','Caprella_count','swimmers_count']].to_csv('audit368.csv',index=False,float_format='%.8g')
Path('event368.json').write_text(json.dumps(R,separators=(',',':'),allow_nan=False,default=int)+'\n')
