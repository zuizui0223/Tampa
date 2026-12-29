from pathlib import Path
import gzip,csv,statistics,urllib.request,json
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
lookup={'153':'46266','201':'46254','142':'46237','277':'46280','162':'46243','240':'44087'}
rows=list(csv.DictReader(open('data/365/wave365.csv')))
batches=defaultdict(list)
for r in rows:
    if float(r['km'])<=35:
        batches[lookup[r['id']],r['date'][:4]].append(r)
def batch(key):
    s,y=key
    u=f'https://www.ndbc.noaa.gov/data/historical/stdmet/{s}h{y}.txt.gz'
    try:
        raw=urllib.request.urlopen(u,timeout=40).read()
        lines=(gzip.decompress(raw) if raw.startswith(b'\x1f\x8b') else raw).decode().splitlines()
        k=lines[0].split().index('WVHT')
        for r in batches[key]:
            x=[float(a[k]) for a in map(str.split,lines[2:]) if '-'.join(a[:3])==r['date'] and float(a[k])<90]
            print('WAVE365',r['site'],r['date'],s,r['km'],len(x),round(statistics.mean(x),4) if x else 'NA')
    except Exception as e:print('FAILED365',key,str(e))
with ThreadPoolExecutor(3) as ex:list(ex.map(batch,batches))
batches.clear()
for r in csv.DictReader(open('data/365/dates365.csv')):
    region=r['site'][:2]
    stations={'BC':'46204','WA':'46088','OR':'46015','BB':'46013'}
    if r['panel']=='NEP' and region in stations:
        r['km']='NA'
        batches[stations[region],r['date'][:4]].append(r)
with ThreadPoolExecutor(3) as ex:list(ex.map(batch,batches))
# Independent archived plant records. Match leaf ID and storage day. Do not pair unkeyed summer samples.
exec(Path('analysis/364_mechanics.py').read_text())
import numpy as np
lookup={}
for r in w:lookup[key(r)]=r
with open('paired365.csv','w') as fp:
    print('day,plant,blade,width_mm,thickness_mm,EI_Nm2',file=fp)
    for k in bend:
        if len(widths[k])==1:
            print(*k,lookup[k]['E'],lookup[k]['F'],st.mean(bend[k]),sep=',',file=fp)
a=np.genfromtxt('paired365.csv',delimiter=',',skip_header=1)
print('PAIRED365',a.shape)
for row in a:print('EI365',','.join('%.9g'%v for v in row))
# Check dependence on part and repeated mechanics labels
from collections import Counter
print('PARTS365',Counter(r.get('D') for r in m if all(j in r for j in 'ABC') and key(r) in bend and len(widths[key(r)])==1),Counter(len(bend[k]) for k in bend if len(widths[k])==1))
print('FIRST365',[r for r in m if all(j in r for j in 'ABC') and key(r)==('0','1','1')][:10])
