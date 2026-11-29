#!/usr/bin/env python3
"""Public reproductive traits dataset acquisition, no invented species traits."""
import urllib.request as U,urllib.parse as P,hashlib,json,csv,io
from pathlib import Path
O=Path('reproductive_traits');O.mkdir(exist_ok=True)
BASE='https://lifesciences.datastations.nl/api/'
DOI='10.17026/DANS-Z5Y-K9RY'
def get(u,cap):
    with U.urlopen(U.Request(u,headers={'User-Agent':'Tampa-seagrass-research/1.0','Accept-Encoding':'identity'}),timeout=40) as r:b=r.read(cap+1)
    assert len(b)<=cap
    return b
r={'doi':DOI,'files':[]}
try:
    b=get(BASE+'datasets/:persistentId/?'+P.urlencode({'persistentId':'doi:'+DOI}),4000000);d=json.loads(b)['data'];v=d['latestVersion'];assert v['versionState']=='RELEASED'
    assert v['datasetPersistentId'].lower().endswith(DOI.lower())
    (O/'metadata.json').write_bytes(b);r['version']=[v['versionNumber'],v['versionMinorNumber']]
    for item in v['files']:
        f=item['dataFile'];n=f['filename'];a={'file':n,'id':f['id'],'size':f.get('filesize'),'restricted':item.get('restricted')};r['files'].append(a)
        if item.get('restricted') or f.get('restricted') or f.get('filesize',0)>2000000:continue
        try:
            raw=get(BASE+'access/datafile/'+str(f['id'])+'?format=original',2000000)
            c=f['checksum'];assert hashlib.new(c['type'].lower().replace('-',''),raw).hexdigest().lower()==c['value'].lower()
            (O/Path(n).name).write_bytes(raw);a['sha256']=hashlib.sha256(raw).hexdigest();a['bytes']=len(raw)
            if n.lower().endswith(('.csv','.tab','.tsv')):
                t=raw.decode('utf-8-sig',errors='replace');a['preview']=t.splitlines()[:7];a['rows']=len(t.splitlines())
        except Exception as e:a['STOP']=repr(e)
except Exception as e:r['STOP']=repr(e)
(O/'manifest.json').write_text(json.dumps(r,indent=2)+'\n');print('TRAIT_JSON '+json.dumps(r))
