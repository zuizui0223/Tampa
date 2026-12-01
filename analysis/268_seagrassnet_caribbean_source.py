#!/usr/bin/env python3
"""Acquire and profile 2026 public SeagrassNet field table, no imputation."""
import csv,io,collections as C,json,hashlib,urllib.request as U
from pathlib import Path
O=Path('seagrassnet_caribbean');O.mkdir(exist_ok=True)
URL='https://doi.pangaea.de/10.1594/PANGAEA.994149?format=textfile'
r={'doi':'10.1594/PANGAEA.994149','url':URL}
try:
    with U.urlopen(U.Request(URL,headers={'User-Agent':'Tampa-seagrass-research/1.0','Accept-Encoding':'identity'}),timeout=80) as f:b=f.read(25000001)
    assert len(b)<=25000000
    (O/'original.tsv').write_bytes(b)
    r.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
    s=b.decode('utf-8-sig');assert '*/' in s and 'PANGAEA.994149' in s
    tab=list(csv.reader(io.StringIO(s.split('*/',1)[1].strip('\r\n')),delimiter='\t'))
    h=tab[0];a=tab[1:];assert len(h)==21 and all(len(x)==21 for x in a)
    counts={str(i):dict(C.Counter(x[i] for x in a)) for i in [1,2,5,6,7,9,10,11,16,17] if len({x[i] for x in a})<=120}
    by=C.defaultdict(list)
    for x in a:by[tuple(x[i] for i in (5,7,8,9,10))].append(x)
    r.update(status='ACQUIRED',header=h,rows=len(a),first=a[:12],last=a[-4:],category_counts=counts,missing_by_column=[sum(not x[i].strip() for x in a) for i in range(21)],quadrat_keys=len(by),rows_per_key=dict(C.Counter(map(len,by.values()))),multirow_examples=[v[:5] for v in by.values() if len(v)>1][:5],within_key_conflicts={h[i]:sum(len({x[i] for x in v if x[i].strip()})>1 for v in by.values()) for i in (2,4,11,14,15,16,17)},metadata=s.split('*/',1)[0][-16000:])
except Exception as e:r.update(status='STOP',reason=repr(e))
(O/'manifest.json').write_text(json.dumps(r,indent=2)+'\n');print('SGN_SOURCE '+json.dumps(r,ensure_ascii=False))
