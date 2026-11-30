#!/usr/bin/env python3
"""Official Dryad public source acquisition. Metadata is not data."""
import hashlib,json,urllib.request as U,urllib.parse as P,io,zipfile,csv
from pathlib import Path
O=Path('brant_source');O.mkdir(exist_ok=True)
DOI='10.5061/dryad.1vhhmgqqz'
BASE='https://datadryad.org'
r={'doi':DOI,'attempts':[],'files':[]}
def get(u,cap=3_000_000):
    with U.urlopen(U.Request(u,headers={'User-Agent':'Tampa-seagrass/1.0','Accept-Encoding':'identity','Accept':'application/json, application/zip, text/csv, */*'}),timeout=30) as f:b=f.read(cap+1)
    assert len(b)<=cap
    return b
def absolute(h):return BASE+h if h.startswith('/') else h
def save(n,b):
    (O/Path(n).name).write_bytes(b)
    a={'name':n,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}
    if n.lower().endswith('.csv'):
        rr=list(csv.reader(io.StringIO(b.decode('utf-8-sig'))));assert len(rr)>1 and len(rr[0])>1
        a.update(rows=len(rr)-1,header=rr[0],first=rr[1:5])
    elif n.lower().endswith('.txt'):a['readme']=b.decode('utf-8-sig',errors='replace')[:18000]
    return a
api=BASE+'/api/v2/datasets/'+P.quote('doi:'+DOI,safe='')
try:
    b=get(api);d=json.loads(b);(O/'metadata.json').write_bytes(b);r['title']=d.get('title');assert 'brant geese' in r['title'].lower()
    ver=json.loads(get(absolute(d['_links']['stash:version']['href'])))
    links=ver['_links'];fl=links.get('stash:files',{}).get('href')
    if not fl:fl=d['_links']['stash:version']['href']+'/files'
    files=json.loads(get(absolute(fl)))['_embedded']['stash:files']
    for f in files:
        n=f['path'];a={'name':n,'size':f.get('size'),'links':f.get('_links')};r['files'].append(a)
        if n not in ('eelgrass_exp1_density.csv','eelgrass_exp2_density.csv','README.txt'):continue
        try:
            u=absolute(f['_links']['stash:download']['href']);raw=get(u);assert not raw.lstrip().startswith((b'<',b'{'))
            if f.get('size') is not None:assert len(raw)==f['size']
            a.update(save(n,raw))
        except Exception as e:a['STOP']=repr(e)
except Exception as e:r['attempts'].append({'url':api,'STOP':repr(e)})
if not any('sha256' in f for f in r['files']):
    try:
        raw=get(api+'/download')
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            r['archive_members']=z.namelist()
            for n in z.namelist():
                if Path(n).name in ('eelgrass_exp1_density.csv','eelgrass_exp2_density.csv','README.txt'):r['files'].append(save(Path(n).name,z.read(n)))
        (O/'source.zip').write_bytes(raw)
    except Exception as e:r['attempts'].append({'url':api+'/download','STOP':repr(e)})
r['status']='ACQUIRED' if all(any(f.get('name')==n and 'sha256' in f for f in r['files']) for n in ('eelgrass_exp1_density.csv','eelgrass_exp2_density.csv','README.txt')) else 'INCOMPLETE'
(O/'manifest.json').write_text(json.dumps(r,indent=2)+'\n');print('BRANT_JSON '+json.dumps(r))
