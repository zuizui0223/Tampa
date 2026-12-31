from predict451 import *
from sim405 import *
scenario=int(sys.argv[1]);sys.argv[1]='1.0'

x=np.load('metric454.npz')
assert list(x['ids'])==list(aa.id) and list(x['taxa'])==species
A=x['combined'];mask=np.isfinite(A[:,:,0])
keep=mask&(mask[:,::-1].cumsum(1)[:,::-1]<=140)
assert (keep.sum(1)==140).all()
valid=keep
count=valid.sum(1)
source=Path('analysis/real409.py').read_text().split('def means(')[0]
source=source.replace('rank=U.argsort','rank=np.where(valid,U,np.inf).argsort').replace('[84,151,165]','[70,126,138]')
exec(source.replace('from sim405 import *','valid=keep;count=valid.sum(1)'))
assert (freq.sum(1)==140).all()
import zlib,base64
i=f.jj.values;s=pd.Index(species).get_indexer(f.taxon)
ag=G[i,:,s]*f.area.values[:,None]
adj=(np.log1p(ag[:,None,:]*hold[i,:,:,s])-np.log1p(ag[:,None,:])).reshape(len(f),36)
z=f[['id','region','site','taxon','seen','share','d','prehs','predpd','epiphytes','m','pred','tide','area']].copy()
z['num']=[V.loc[k,t] for k,t in zip(z.id,z.taxon)]
z['date']=aa.date.values[i]
assert len(z)==1068 and np.array_equal(z.num>0,z.seen)
z=pd.concat([z.reset_index(drop=True),pd.DataFrame(adj).add_prefix('a_')],axis=1)
z.to_csv('panel475.csv',index=False)
b=base64.b64encode(zlib.compress(z.to_csv(index=False,float_format='%.12g').encode(),9)).decode()
for j in range(0,len(b),3500):print('R475',b[j:j+3500])
