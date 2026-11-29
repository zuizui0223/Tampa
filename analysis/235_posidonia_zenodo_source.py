#!/usr/bin/env python3
"""Fetch public Zenodo record files with checksum; no guessing contents."""
import hashlib,json,urllib.request as U,urllib.parse as P,csv,io
from pathlib import Path
O=Path('posidonia_source');O.mkdir(exist_ok=True)
def get(u,lim):
    with U.urlopen(U.Request(u,headers={'User-Agent':'Tampa-genetic-data/1.0','Accept-Encoding':'identity'}),timeout=40) as r:b=r.read(lim+1)
    if len(b)>lim:raise ValueError('size cap')
    return b
r={'record':8210271,'doi':'10.5061/dryad.dfn2z3577','files':[]}
try:
    raw=get('https://zenodo.org/api/records/8210271',2_000_000);d=json.loads(raw)
    assert 'Posidonia australis' in d['metadata']['title'] and ('seedling' in d['metadata']['title'].lower())
    (O/'metadata.json').write_bytes(raw);r['title']=d['metadata']['title']
    for f in d['files']:
        n=f['key'];rec={'file':n,'size':f['size'],'checksum':f['checksum']};r['files'].append(rec)
        if f['size']>5_000_000 or not n.lower().endswith(('.csv','.md','.txt')):continue
        try:
            u=f['links']['self'];b=get(u,5_000_000);assert len(b)==f['size']
            alg,chk=f['checksum'].split(':',1);assert hashlib.new(alg,b).hexdigest()==chk
            (O/Path(n).name).write_bytes(b);rec['sha256']=hashlib.sha256(b).hexdigest()
            if n.lower().endswith('.csv'):
                rows=list(csv.reader(io.StringIO(b.decode('utf-8-sig'))));rec['rows']=len(rows);rec['preview']=rows[:8];rec['widths']=sorted(set(map(len,rows)))
        except Exception as e:rec['STOP']=repr(e)
except Exception as e:r['STOP']=repr(e)
(O/'manifest.json').write_text(json.dumps(r,indent=2)+'\n');print('POSIDONIA_JSON '+json.dumps(r))
