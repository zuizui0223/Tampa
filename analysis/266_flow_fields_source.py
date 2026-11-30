#!/usr/bin/env python3
"""Acquire new published flow fields and inspect files; no synthetic observations."""
import csv,hashlib,io,json,urllib.request as U,urllib.parse as P
from pathlib import Path
O=Path('flow_source');O.mkdir(exist_ok=True)
u='https://doi.pangaea.de/10.1594/PANGAEA.995605?format=textfile'
def get(url,cap):
    with U.urlopen(U.Request(url,headers={'User-Agent':'Tampa-seagrass/1.0','Accept-Encoding':'identity'}),timeout=45) as f:b=f.read(cap+1)
    assert len(b)<=cap
    return b
r={'doi':'10.1594/PANGAEA.995605','url':u,'files':[]}
try:
    b=get(u,2000000);s=b.decode('utf-8-sig');assert '*/' in s and 'PANGAEA.995605' in s
    (O/'table.tsv').write_bytes(b);r['table_sha256']=hashlib.sha256(b).hexdigest()
    rows=list(csv.reader(io.StringIO(s.split('*/',1)[1].strip('\r\n')),delimiter='\t'));r['header']=rows[0];r['rows']=rows[1:];r['metadata']=s.split('*/',1)[0][-5000:]
    for x in rows[1:]:
        if len(x)<6:continue
        for v in x:
            if not v.startswith('https://') or not (v.endswith('.nc') or v.endswith('.pdf')):continue
            a={'url':v};r['files'].append(a)
            try:
                if v.endswith('.nc') and any('piv' in y.lower() for y in x):a['state']='SKIP_PIV_SIZE';continue
                raw=get(v,40_000_000);assert raw.startswith((b'CDF',b'\x89HDF',b'%PDF'))
                n=Path(P.urlparse(v).path).name;(O/n).write_bytes(raw)
                a.update(state='ACQUIRED',file=n,bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),md5=hashlib.md5(raw).hexdigest())
                if v.endswith('.nc'):
                    from netCDF4 import Dataset
                    with Dataset('inmemory',memory=raw) as d:
                        a['dimensions']={k:len(v) for k,v in d.dimensions.items()}
                        a['variables']={k:{'dims':list(v.dimensions),'shape':list(v.shape),'units':str(getattr(v,'units','')),'description':str(getattr(v,'long_name',''))} for k,v in d.variables.items()}
            except Exception as e:a.update(state='STOP',reason=repr(e))
    r['status']='TABLE_ACQUIRED'
except Exception as e:r.update(status='STOP',reason=repr(e))
(O/'manifest.json').write_text(json.dumps(r,indent=2)+'\n');print('FLOW_SOURCE '+json.dumps(r))
