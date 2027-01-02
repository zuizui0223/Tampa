import numpy as np,ctypes as ct,json,sys,re,subprocess
from pathlib import Path
s=Path('beam429new.cpp').read_text().replace('ms=rho*b*d','ms=1350*b*d').replace('double bulk=u,','double bulk=u+params[0],')
s=s.replace('double bulk=u+', '''auto obs=[&](double z,int j){
 double a=clamp(z/L,0.,1.)*20;
 int i=min(19,int(a));int pos=2+42*(it%N)+i*2+j;
 return params[pos]*(1-a+i)+params[pos+2]*(a-i);
 };
 double bulk=u+''')
s=s.replace('u=bulk*factor;du=dbulk*factor;', 'u=bulk*factor;du=dbulk*factor;if(params[1]){u=obs(Z-.5*ds*cos(a),0);du=obs(Z-.5*ds*cos(a),1);}')
s=s.replace('double X=0,Y=0','double reaction=0,X=0,Y=0').replace('DX+=fx;', 'reaction+=wx-ds*ms*.5*(ax0+ex);DX+=fx;').replace('hypot(FX,FY)','abs(reaction)')
Path('sensor.cpp').write_text(s)
subprocess.run('g++ -std=c++17 -O3 -shared -fPIC sensor.cpp -o sensor.so'.split(),check=True)
exec(Path('analysis/drag461.py').read_text().split('for case,b,d')[0].replace('beam429.so','sensor.so'))
q=np.load('reduced471.npz');mode=int(sys.argv[1]);names=[k[14:-5] for k in q.files if k.startswith('IE_F_Eta_Leaf_') and k.endswith('_Fmax')]
print('R473',json.dumps(['keys',mode,len(names),names[:4]]))
for key in names:
 p='IE_U_Profile_z_'+key+'_'
 if p+'Z' not in q or '_f0' not in key or 'W' not in key:continue
 T={'05':2.01,'07':1.44,'09':1.12}.get(key.split('_f')[1][:2])
 if not T:continue
 zz=q[p+'Z'].ravel()/100
 cols=[q['IE_U_Raw_'+key+f'_Z{j:02d}_u_phi'][:,0] for j in range(1,len(zz)+1) if 'IE_U_Raw_'+key+f'_Z{j:02d}_u_phi' in q]
 if len(cols)!=len(zz):continue
 flow=np.array([np.interp(np.arange(402)/402,np.arange(len(c))/len(c),c,period=1.) for c in cols])
 good=np.isfinite(flow).all(1)&np.isfinite(zz)
 print('PROFILE',key,len(cols),good.sum(),zz)
 order=np.argsort(zz);zz=zz[order];flow=flow[order];good=good[order]
 if good.sum()<3:
  print("SKIP",key);continue
 c=np.fft.rfft(flow[good],axis=1)[:,:4]/flow.shape[1]
 grid=np.linspace(.045,.145,21)
 co=np.array([np.interp(grid,zz[good],a) for a in c.T])
 co[1:]*=2
 mean=co[0].real.mean();U=np.linalg.norm(co[1:].mean(1))
 f=q['IE_F_Eta_Leaf_'+key+'_F_phi'].ravel()
 if not np.isfinite(f).any() or U<.001:continue
 out=[]
 for measured in [0,1]:
  N=1200
  phase=np.exp(2j*np.pi*np.outer((np.arange(N)+.5)/N,np.arange(4)))
  table=np.stack([(phase@co).real,((phase*(2j*np.pi*np.arange(4)/T))@co).real],axis=-1)
  par=np.r_[mean,measured,table.ravel()]
  k=np.empty((3,N,101,4));s=np.zeros(34)
  ret=fn(U,T,.1,.003,.00012,4.8e9*.003*.00012**3/12,8,N,24,3,1,par,0,k,s,1.)
  out.append([float(s[13:].reshape(3,7)[:,6].mean()),int(ret),s[2],s[3],s[11]/(s[7]+s[12])])
 print('R473',json.dumps([mode,key,T,U,mean,float(np.nanmax(abs(f))),out]))
