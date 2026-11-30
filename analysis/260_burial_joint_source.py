#!/usr/bin/env python3
"""Acquire independent Munkes sediment burial data and audit actual plot/date support."""
import csv,io,hashlib,json,collections as C,urllib.request as U
from pathlib import Path
O=Path('burial_joint');O.mkdir(exist_ok=True)
u='https://doi.pangaea.de/10.1594/PANGAEA.849670?format=textfile'
r={'doi':'10.1594/PANGAEA.849670','url':u}
try:
    with U.urlopen(U.Request(u,headers={'User-Agent':'Tampa-research/1.0','Accept-Encoding':'identity'}),timeout=50) as f:b=f.read(3000001)
    assert len(b)<=3000000
    (O/'burial.tsv').write_bytes(b);r.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
    s=b.decode('utf-8-sig');assert '*/' in s and 'PANGAEA.849670' in s
    rows=list(csv.reader(io.StringIO(s.split('*/',1)[1].strip('\r\n')),delimiter='\t'));h=rows[0]
    assert len(h)==9 and all(len(x)==9 for x in rows)
    d=rows[1:];r.update(status='ACQUIRED',header=h,rows=len(d),first=d[:8],last=d[-8:],categories={h[i]:dict(C.Counter(x[i] for x in d)) for i in range(5)},key_repeats=dict(C.Counter(C.Counter(tuple(x[:5]) for x in d).values())),missing_by_column=[sum(not x[i].strip() for x in d) for i in range(9)],metadata=s.split('*/',1)[0][-12000:])
except Exception as e:r.update(status='STOP',reason=repr(e))
(O/'manifest.json').write_text(json.dumps(r,indent=2)+'\n');print('BURIAL_SOURCE '+json.dumps(r))
