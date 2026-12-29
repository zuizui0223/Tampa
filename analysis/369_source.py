"""Extract and verify public supplements. No imputation across panels."""
import csv,io,hashlib,urllib.request,openpyxl,os
from pathlib import Path
def sheet(p,n,h):
 url='https://pmc-oa-opendata.s3.amazonaws.com/PMC'+p+'.1/'+n
 f=Path(os.environ.get('CACHEDIR','.'))/n
 b=f.read_bytes() if f.exists() else urllib.request.urlopen(url,timeout=90).read()
 assert hashlib.sha256(b).hexdigest()==h
 return openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
s=sheet('5444370','peerj-05-3360-s001.xlsx','e9c98c9004a5f58c600fa835dd167cd2b2191d5324589ff1ac6916107f7a68f3')
u=list(s['uni'].values);m=list(s['multi'].values)
assert len(u)==len(m)==137
with open('corte369.csv','w') as f:
 w=csv.writer(f);w.writerow(['site','month','unidentified'])
 for a,b in zip(u[1:],m[1:]):
  assert a[2]==b[0]
  w.writerow([b[0],a[1],b[m[0].index('Amphipoda.sp.1')]])
s=sheet('7568853','peerj-08-10188-s001.xlsx','6205ed58114fce3a886e446377a7a7c2b14278be4361cfadbbf1a55ffa533b28')
seen=set()
with open('filosa369.csv','w') as f:
 w=csv.writer(f);w.writerow(['test','unit','replicate','treatment','value','possible_overlap'])
 for i,b in enumerate(s):
  for x in list(b.values)[1:]:
   lab=i in (1,4)
   val=x[[4,2,3,4,3][i]]
   key=(x[1],x[2],val)
   w.writerow([b.title,'fraction' if lab else 'count',x[2] if i==4 else x[1],str(x[0])+('/'+str(x[1]) if i==4 else ''),val,int(i==2 and key in seen)])
   if i==0:seen.add(key)
