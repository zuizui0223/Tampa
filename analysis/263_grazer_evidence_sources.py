#!/usr/bin/env python3
"""Acquire exact author workbook of 2025 green turtle meta-analysis; official 4TU source attempt."""
import collections as C, hashlib,io,json,urllib.request as U
from pathlib import Path
import openpyxl
O=Path('grazer_sources');O.mkdir(exist_ok=True)
def fetch(u,cap=12_000_000):
    with U.urlopen(U.Request(u,headers={'User-Agent':'Tampa-research/1.0','Accept-Encoding':'identity'}),timeout=40) as f:b=f.read(cap+1)
    assert len(b)<=cap
    return b
def sha(b):return hashlib.sha256(b).hexdigest()
def audit_book(b):
    w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
    out={}
    for s in w:
        rows=[list(x) for x in s.values if any(y is not None for y in x)]
        header=[str(x) if x is not None else None for x in rows[0]]
        out[s.title]={'rows':len(rows),'header':header,'first':[[str(x) if x is not None else None for x in y] for y in rows[1:5]],'category_counts':{str(i):dict(C.Counter(str(x[i]) if i<len(x) else 'None' for x in rows[1:])) for i,h in enumerate(header) if h and ('Response.Cat' in h or 'Response.Variable' in h or 'Grazing.Type' in h or 'Focal.Type' in h)}}
    return out
r={}
try:
    u='https://raw.githubusercontent.com/FuentesLab/Bimini_Grazing_Meta-analysis/1355b59af240f9a538df52253a0e720046497a17/Metadata_Grazing_Meta-analysis.xlsx'
    b=fetch(u);assert hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()=='beac637f13785d0549a0d07fd05ffe45b25af644'
    (O/'turtle_meta.xlsx').write_bytes(b);r['turtle_meta']={'status':'ACQUIRED','url':u,'sha256':sha(b),'bytes':len(b),'sheets':audit_book(b)}
except Exception as e:r['turtle_meta']={'status':'STOP','reason':repr(e)}
# 4TU documented public v2 API for published datasets; no access bypass.
try:
    d=json.loads(fetch('https://data.4tu.nl/v2/articles/19106918',3000000))
    assert 'Fish grazing enhanced by nutrient enrichment' in d['title']
    (O/'smulders_metadata.json').write_text(json.dumps(d,indent=2))
    a={'status':'METADATA','doi':d['doi'],'title':d['title'],'files':[]};r['smulders']=a
    for f in d['files']:
        rec={'name':f['name'],'size':f.get('size'),'url':f.get('downloadUrl',f.get('download_url'))};a['files'].append(rec)
        if not rec['url'] or (rec['size'] or 0)>10000000:continue
        try:
            b=fetch(rec['url']);assert not b.lstrip().startswith(b'<')
            if rec['size'] is not None:assert len(b)==rec['size']
            h=f.get('computed_md5') or f.get('supplied_md5')
            if h:assert hashlib.md5(b).hexdigest()==h
            (O/('smulders_'+Path(rec['name']).name)).write_bytes(b)
            rec.update(sha256=sha(b),bytes=len(b))
            if rec['name'].lower().endswith('.xlsx'):rec['sheets']=audit_book(b)
            elif rec['name'].lower().endswith(('.csv','.txt')):rec['preview']=b.decode('utf-8-sig',errors='replace').splitlines()[:6]
            a['status']='ACQUIRED'
        except Exception as e:rec['STOP']=repr(e)
except Exception as e:r['smulders']={'status':'STOP','reason':repr(e)}
(O/'manifest.json').write_text(json.dumps(r,indent=2)+'\n');print('GRAZER_SOURCE '+json.dumps(r))
