#!/usr/bin/env python3
"""Official PANGAEA experimental sources: raw bytes and schema audit."""
import collections as C, csv, hashlib, io, json, urllib.request as U
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
O=Path('infection_experiments');O.mkdir(exist_ok=True)
def one(id):
    u=f'https://doi.pangaea.de/10.1594/PANGAEA.{id}?format=textfile';r={'doi':f'10.1594/PANGAEA.{id}','url':u}
    try:
        with U.urlopen(U.Request(u,headers={'User-Agent':'Tampa-research/1.0','Accept-Encoding':'identity'}),timeout=45) as f:b=f.read(10_000_001)
        assert len(b)<=10_000_000
        (O/(str(id)+'.tsv')).write_bytes(b);r.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
        s=b.decode('utf-8-sig');assert '*/' in s and f'PANGAEA.{id}' in s
        rr=list(csv.reader(io.StringIO(s.split('*/',1)[1].strip('\r\n')),delimiter='\t'));assert all(len(x)==len(rr[0]) for x in rr)
        r.update(status='ACQUIRED',header=rr[0],rows=len(rr)-1,first=rr[1:5],last=rr[-3:],unique_low_cardinality={str(i):dict(C.Counter(x[i] for x in rr[1:])) for i in range(len(rr[0])) if len({x[i] for x in rr[1:]})<=16},metadata=s.split('*/',1)[0][-9000:])
    except Exception as e:r.update(status='STOP',reason=repr(e))
    return str(id),r
if __name__=='__main__':
    with ThreadPoolExecutor(max_workers=3) as p:r=dict(p.map(one,(897184,869862,869863)))
    (O/'manifest.json').write_text(json.dumps(r,indent=2)+'\n');print('INFECTION_SOURCE '+json.dumps(r))
