import pandas as pd,numpy as np,json,subprocess
from pathlib import Path
waves=list(zip([.05,.101,.154,.206,.089,.167,.066,.128],[2]*4+[1.4]*2+[1.1]*2))
lab=[];obs={}
for row in pd.read_csv('data/366/fig11.csv').itertuples(index=False):
 hd=row.material=='HDPE'
 E,d,rho=(.93e9,.0004,950) if hd else (5e5,.0019,670)
 name=row.material+str(row.length_cm)
 obs[name]=float(np.median(10**((237.4-np.array(row[2:]))/406.8)))
 for u,t in waves:lab.append([name,u,t,row.length_cm/100,.02,d,E*.02*d**3/12,rho])
z=pd.read_csv('data/365/paired.csv')
grass=[[str(i),u,t,.15,r.width/1000,r.thickness/1000,r.EI,1000] for i,r in z.iterrows() for u,t in waves]
def solve(rows,m=5,N=300,cycles=12,cd=2,cm=1,damp=.02):
 data=''.join(' '.join(map(str,row[1:]+[cd,cm,damp,m,N,cycles]))+'\n' for row in rows)
 a=np.fromstring(subprocess.check_output(['./beam'],input=data.encode()).decode(),sep=' ').reshape(len(rows),9)
 x=pd.DataFrame(rows,columns='label U T L b d EI rho'.split())
 for k,v in zip('force angle drift quarter mid tip aq am at'.split(),a.T):x[k]=v
 x['valid']=(x.force>0)&(x.angle<np.pi/2)&(x.drift<.01)&np.isfinite(a).all(1)
 return x
def check(h):
 return {k:[int(g.valid.sum()),float(g.force.median()),float(g.tip.median())] for k,g in h.groupby('label',sort=False)}
R={'observed':obs}
a=solve(lab)
a.to_csv('lab374.csv',index=False)
R['base']=check(a)
for key,kw in [('fine',dict(N=600)),('m7',dict(m=7,N=600)),('m3',dict(m=3)),('longer',dict(cycles=20)),('damp005',dict(damp=.005)),('damp05',dict(damp=.05)),('cd1',dict(cd=1)),('cm2',dict(cm=2))]:
 r=solve(lab,**kw)
 R[key]=check(r)
 R[key+'_case']=r[(r.label=='HDPE10')&(r.U==.066)][['force','quarter','mid','tip']].iloc[0].to_list()
 if key=='m7':fine=r
print(R['base'],R['m7'],flush=True)
R['target']=a[a.label=='HDPE10'][['U','T','force','quarter','mid','tip','valid']].values.tolist()
R['mae']=float(np.mean([abs(R['base'][k][1]-v) for k,v in obs.items()]))
assert len(a)==64 and len(grass)==688
rigid=solve([['limit',.1,2,.1,.02,.0004,100.,950]])
assert abs(rigid.tip.iloc[0]-1)<.001 and abs(rigid.force.iloc[0]-1)<.001
R['rigid']=[float(rigid.tip.iloc[0]),float(rigid.force.iloc[0])]
def summary(h):
 out=dict(n=len(h),leaf=float(h.force.median()),count=int(((h.force<1)&(h.tip>1.1)).sum()))
 for k in ['quarter','mid','tip']:
  x=h[k]
  out[k]=[float(x.median()),int((x>1.10).sum()),int((x<1).sum()),int((5*h.U**2*x>.05).sum()),int(((5*h.U**2*x>.05)&(5*h.U**2<=.05)).sum()),int(((5*h.U**2*x<=.05)&(5*h.U**2>.05)).sum())]
 return out
g=solve(grass)
g.to_csv('grass374.csv',index=False)
R['grass']=summary(g[g.valid])
print(R['grass'],flush=True)
h=solve(grass,m=7,N=600)
h.to_csv('fine374.csv',index=False)
both=h.valid&g.valid
R['n_fine']=int(h.valid.sum())
R['joint']=summary(g[both])
R['joint_fine']=summary(h[both])
R['error']={k:np.quantile(abs(g.loc[both,k]-h.loc[both,k]),[.5,.95,1]).tolist() for k in ['force','quarter','mid','tip']}
R['stable_amplified']=int((both&(g.tip>1.1)&(h.tip>1.1)&(g.force<1)&(h.force<1)).sum())
R['stable_tip_only']=int((both&(g.tip>1.1)&(h.tip>1.1)&(g.quarter<1)&(h.quarter<1)).sum())
R['stable_cross']=int((both&(g.tip*5*g.U**2>.05)&(h.tip*5*h.U**2>.05)&(g.quarter*5*g.U**2<=.05)&(h.quarter*5*h.U**2<=.05)).sum())
print(R['error'],R['stable_amplified'],R['stable_tip_only'],R['stable_cross'])
assert R['base']['HDPE10'][0]==8
assert abs(R['base']['HDPE10'][1]-R['m7']['HDPE10'][1])<.001
assert R['n_fine']>0 and R['joint']['n']>0
print('OUTPUT374',json.dumps(R,allow_nan=False))
Path('beam374.json').write_text(json.dumps(R,allow_nan=False,indent=2)+'\n')
