#!/usr/bin/env python3
"""Public Elkhorn restoration workbooks and metadata, source-verified schema audit."""
import urllib.request as U,json,hashlib,io,collections as C,sys
from pathlib import Path
import openpyxl
O=Path('elkhorn_animals');O.mkdir(exist_ok=True)
def get(u,lim):
    with U.urlopen(U.Request(u,headers={'User-Agent':'Tampa-seagrass-research/1.0','Accept-Encoding':'identity'}),timeout=40) as r:b=r.read(lim+1)
    assert len(b)<=lim
    return b
j=json.loads(get('https://zenodo.org/api/records/4893661',3000000));assert 'Elkhorn Slough eelgrass restoration' in j['metadata']['title']
(O/'metadata.json').write_text(json.dumps(j,indent=2))
want={'Dryad_EelgrassMonitoring_11052020.xlsx':'e8a89d6fc832c659b56b4f77e539c479','Macrofaunal_Diversity_Data_withReadMe.xlsx':'0a2cf9fed3dd4c95b20cfab93432bb00'}
out={'record':4893661,'doi':'10.7291/D1M96K','files':[]}
for f in j['files']:
    n=f['key']
    if n not in want:continue
    r={'file':n};out['files'].append(r)
    try:
        b=get(f['links']['self'],2000000);assert len(b)==f['size'] and hashlib.md5(b).hexdigest()==want[n] and f['checksum']=='md5:'+want[n]
        (O/n).write_bytes(b)
        r.update(sha256=hashlib.sha256(b).hexdigest(),bytes=len(b),sheets={})
        w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
        for s in w:
            rows=[list(a) for a in s.values];nz=[a for a in rows if any(x is not None for x in a)]
            width=min(55,s.max_column or 55)
            r['sheets'][s.title]={'rows':len(rows),'nonempty':len(nz),'columns':s.max_column,'preview':[(list(map(lambda x:str(x) if x is not None else None,a[:width]))) for a in nz[:(70 if 'read' in s.title.lower() else 6)]]}
        r['state']='ACQUIRED'
    except Exception as e:r.update(state='STOP',reason=repr(e))
(O/'manifest.json').write_text(json.dumps(out,indent=2)+'\n')
print('ELKHORN_JSON '+json.dumps(out))
