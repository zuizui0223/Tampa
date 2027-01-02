import numpy as np,pandas as pd,json
from scipy.stats import t
def emit(*x): print('R532',json.dumps(x,allow_nan=False,default=int))
p=pd.read_csv('paired524.csv')
sp=[x for x in pd.read_csv('results/amphipods356.csv',index_col=0).index if x+'1' in p]
base=['U1','A1','D1','M1','E1','M0','E0']
d=p[p.lag==2].dropna(subset=base+['mean1']).reset_index(drop=True)
assert len(d)==164 and len(sp)==23
emit('cols',[(x,int(d[x].count())) for x in d if not x.endswith('0')])
emit('sites',d.groupby('site1').size().to_dict())
emit('sp',[[x,*[int((d[x+j]>0).sum()) for j in '01']] for x in sp])
import glob
emit('files',[x for x in glob.glob('results/*') if any(i in x for i in ['site','coord','feed','trait','graze','diet','connect'])][:70])
