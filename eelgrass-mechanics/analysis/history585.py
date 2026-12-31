import numpy as np,json,zipfile,re
from pathlib import Path
from scipy.signal import resample,detrend
def log(*x):print('R585',json.dumps(x))
bank={};labels={}
def finish(k,rows):
 log(k,len(rows))
 assert len(rows)>1
 labels[k]=[z[0] for z in rows]
 a=np.stack([resample(detrend(z[1],type='constant' if k=='regular' else 'linear'),600) for z in rows])
 # taper nonperiodic ends before periodic extension
 if k!='regular':
  from scipy.signal.windows import tukey
  a*=tukey(600,.1)
 z=np.fft.rfft(a);z[:,0]=0;z[:,49:]=0
 a=np.fft.irfft(z)
 a/=a.std(1,keepdims=True)
 assert np.isfinite(a).all()
 bank[k]=a
 pow=abs(z)**2
 log('spectrum',k,np.percentile(pow.argmax(1),[10,50,90]).tolist(),np.median(pow[:,13:].sum(1)/pow.sum(1)))
q=np.load('reduced471.npz')
rows=[]
for k in sorted(q.files):
 if not k.endswith('_u_phi') or not re.search(r'_f0[579]_W',k):continue
 a=q[k][:,0]
 if np.isfinite(a).all() and np.std(a)>1e-6:rows.append((k,np.tile(a,6)))
finish('regular',rows)
rows=[]
z=zipfile.ZipFile('sources/u.zip')
files=sorted(k for k in z.namelist() if re.fullmatch('u/[0-9]{8}.u[567][123]',k))
good=0;series=0
for k in files:
 a=np.frombuffer(z.read(k),dtype='<f4')
 if len(a)!=24576:continue
 series+=1
 b=a.reshape(-1,384)
 use=np.flatnonzero((np.isfinite(b)&(b!=0)&(abs(b)<1000)).all(1)&(b.std(1)>1))
 good+=len(use)
 if len(use) and k.endswith('2'):
  j=use[len(use)//2];rows.append((k+'@'+str(j*384),b[j].astype(float)))
log('dune',len(files),series,good)
finish('irregular',rows)
rows=[]
for p in sorted(Path('sources').glob('*.dat')):
 a=np.loadtxt(p)
 ok=(a[:,15:19].min(1)>=70)&(a[:,11:15].min(1)>=10)&np.isfinite(a[:,3])&(abs(a[:,3])<2)
 if ok.sum()<.95*len(ok) or len(ok)<1200:continue
 u=np.interp(np.arange(len(a)),np.flatnonzero(ok),a[ok,3])
 if np.std(u[:1200])>0:rows.append((p.name,u[:1200]))
finish('turbulent',rows)
np.savez_compressed('bank584.npz',**bank)
Path('labels.json').write_text(json.dumps(labels))
