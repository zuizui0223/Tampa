#!/usr/bin/env python3
"""Official Carroll 2019 seed predation archive acquisition. No access bypass."""
import csv,io,json,hashlib,zipfile,urllib.request as U,collections as C
from pathlib import Path,PurePosixPath
O=Path('seed_seascape_source');O.mkdir(exist_ok=True)
URL='https://digitalcommons.georgiasouthern.edu/context/biology-data/article/1002/type/native/viewcontent'
r={'doi':'10.20429/data.2019.01','public_download_url':URL,'paper':'10.1111/1365-2745.13154'}
try:
    with U.urlopen(U.Request(URL,headers={'User-Agent':'Tampa-seagrass-research/1.0','Accept-Encoding':'identity'}),timeout=40) as f:
        b=f.read(3000001);r['final_url']=f.url;r['content_type']=f.headers.get('Content-Type')
    assert len(b)<=3000000 and zipfile.is_zipfile(io.BytesIO(b)), 'Not verified ZIP'
    (O/'source.zip').write_bytes(b);r.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        r['members']=[]
        for x in z.infolist():
            a={'name':x.filename,'size':x.file_size};r['members'].append(a)
            if x.is_dir() or x.file_size>2000000 or PurePosixPath(x.filename).suffix.lower() not in ('.csv','.txt','.md','.r','.tsv'):continue
            raw=z.read(x);a['sha256']=hashlib.sha256(raw).hexdigest()
            s=raw.decode('utf-8-sig',errors='replace')
            if x.filename.lower().endswith(('.csv','.tsv')):
                sep='\t' if x.filename.lower().endswith('.tsv') else ','
                rr=list(csv.reader(io.StringIO(s),delimiter=sep))
                a.update(rows=len(rr)-1,header=rr[0],preview=rr[1:5],row_widths=dict(C.Counter(map(len,rr[1:]))))
            else:a['preview']=s[:5000]
    r['state']='ACQUIRED_UNVALIDATED'
except Exception as e:r.update(state='STOP',reason=repr(e))
(O/'manifest.json').write_text(json.dumps(r,indent=2)+'\n')
print('SEASCAPE_SOURCE '+json.dumps(r))
