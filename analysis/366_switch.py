"""Split the 'other' class, identify state changes at fixed geometry."""
import json,pandas as pd,numpy as np
def annotate(a,g=.05):
 a=a.copy()
 a['fixed']=5*a.U**2
 a['load']=a.fixed*a.tip
 a['state']=np.select([~a.ok,a.tip>1.10,a.fixed<=g+1e-9,(a.load<=g)&(a.fixed<=2*g+1e-9),a.load<=g,(a.fixed>2*g+1e-9)&(a.load<=2*g),a.load<=2*g],['excluded','amplification','low_load','substitution','flex_only','complement','strong_sufficient'],'both_fail')
 return a
a=annotate(pd.read_csv('rotation366.csv'))
r={'grid':a.state.value_counts().to_dict()}
r['example']=a.query('U in [0.12,0.16,0.20] and T in [2,4,5] and EI in [1e-6,1e-4]')[['U','T','EI','fixed','load','state']].to_dict('records')
r['amp_range']=a[a.state=='amplification'][['T','U','EI','tip','load']].agg(['min','max']).to_dict()
f=pd.read_csv('rod366.csv')
r['measured_inputs']={str(g):annotate(f,g).state.value_counts().to_dict() for g in [.025,.05,.1]}
r['periods']=pd.crosstab(annotate(f).state,f['T']).to_dict()
for c in ['U','T','EI']:
 y=a[a.ok].groupby([j for j in ['U','T','EI'] if j!=c]).state.agg(set)
 r['vary_'+c]=dict(groups=len(y),switch=sum({'substitution','complement'}<=v for v in y),either=sum(bool({'substitution','complement'}&v) for v in y))
r['common']={}
for col in ['tip0.05','middle0.05']:
 u=pd.DataFrame({k:pd.read_csv('rod'+k+'366.csv')[col] for k in ['','Short','Long','Stiff','Soft']})
 u=u[~u.eq('excluded').any(axis=1)]
 r['common'][col]={'all_valid':len(u),'stable':u[u.nunique(axis=1)==1].iloc[:,0].value_counts().to_dict()}
print('SWITCH366',r['common'],r['vary_U'])
open('switch366.json','w').write(json.dumps(r,indent=2,allow_nan=False)+'\n')
