import scipy.io as s,io,json,numpy as np,warnings
warnings.filterwarnings("ignore",message="Duplicate variable name")
def read(p):
 d=s.loadmat(p);h=d['__function_workspace__'].tobytes()
 v=s.loadmat(io.BytesIO(open(p,'rb').read(128)+h[8:16+int.from_bytes(h[12:16],'little')]),simplify_cells=True)
 return v
def tables(p):return read(p)['__function_workspace__'][0,0].MCOS[0][3]
import zipfile,hashlib,urllib.request,pathlib,pandas as pd
def get(file,path,digest):
 p=pathlib.Path(file)
 if not p.exists():urllib.request.urlretrieve('https://data.uni-hannover.de/dataset/6f423109-28cf-48ec-9bf5-d6dff7b0ca5d/resource/'+path,file)
 assert hashlib.file_digest(open(file,'rb'),'sha256').hexdigest()==digest
get('vs.zip','0a7fab6e-b769-4709-8de4-a334a170e0c9/download/velocitystructure.zip','9931cf8332aa4777ca81ac9096d9a2629965936cd39201f60fa88a2804ee8f45')
get('full_table.mat','b9a71026-8cd2-4243-a9d6-dde315369579/download/full_table.mat','b289d9c159c1868fc1e541992953790305136d11dad77da5405f15706b4ba5ca')
t=tables('full_table.mat')
data=[]
for m,k in enumerate([21,28,35]):
 for j in range(4):
  q=dict(zip(t[k],t[k-5]))
  data.append(pd.DataFrame(dict(m=m,T=q['T'],depth=q['d'],z=q['ADVh'],adv=j+1,rms=q['uwrms_adv'+str(j+1)],H=q['H_in'])))
a=pd.concat(data,ignore_index=True)
ph=[]
with zipfile.ZipFile('vs.zip') as z:
 for name in z.namelist():
  _,depth,_,T,H=name[:-4].split('_')
  pathlib.Path('tmp366.mat').write_bytes(z.read(name))
  t=tables('tmp366.mat')
  for k in range(12):
   i=len(t)-88+7*k
   assert list(t[i+5])[-2:]==['PhaseAvg','Phase'],(name,len(t),i)
   for h,v,p in zip(t[i][1],t[i][7],t[i][8]):
    if np.size(v)<.95*50*int(T) or not np.isfinite(v).all():continue
    ph.append([k//4,int(T),[.5,.627,.833][int(depth)-1],h,k%4+1,int(H)/100,len(v),np.std(v),max(abs(v-v.mean())),np.ptp(p)])
b=pd.DataFrame(ph,columns=['m','T','depth','z','adv','H','n','phase_rms','peak','span'])
assert len(a)==672
f=a.merge(b,how='left',validate='1:1')
f.to_csv('waves366.csv',index=False,float_format='%.9g')
print('waves',len(b),f.count().to_dict(),f.depth.unique(),f.span.describe())
