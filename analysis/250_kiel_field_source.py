#!/usr/bin/env python3
"""Acquire original public Kiel field data, no inferred columns or imputation."""
import csv,hashlib,io,json,urllib.request as U
from pathlib import Path
O=Path('kiel_field');O.mkdir(exist_ok=True)
u='https://doi.pangaea.de/10.1594/PANGAEA.984656?format=textfile'
r={'doi':'10.1594/PANGAEA.984656','url':u}
try:
    with U.urlopen(U.Request(u,headers={'User-Agent':'Tampa-seagrass/1.0','Accept-Encoding':'identity'}),timeout=60) as f:b=f.read(5_000_001)
    assert len(b)<=5_000_000
    (O/'field.tsv').write_bytes(b);r.update(sha256=hashlib.sha256(b).hexdigest(),bytes=len(b))
    s=b.decode('utf-8-sig');assert '*/' in s and 'PANGAEA.984656' in s
    rr=list(csv.reader(io.StringIO(s.split('*/',1)[1].strip('\r\n')),delimiter='\t'))
    r.update(header=rr[0],rows=len(rr)-1,width_counts={str(k):sum(len(x)==k for x in rr[1:]) for k in sorted(set(map(len,rr[1:])))},first=rr[1:8],last=rr[-4:],metadata=s.split('*/',1)[0][-10000:])
    r['status']='ACQUIRED'
except Exception as e:r.update(status='STOP',reason=repr(e))
(O/'manifest.json').write_text(json.dumps(r,indent=2)+'\n');print('KIEL_JSON '+json.dumps(r))
