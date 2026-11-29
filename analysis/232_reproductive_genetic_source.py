#!/usr/bin/env python3
"""Public data acquisition for independent reproduction/genotype/connectivity sources."""
import json, urllib.request as U, urllib.parse as P, hashlib, zipfile, io, concurrent.futures as F
from pathlib import Path
OUT=Path('new_reproductive_sources');OUT.mkdir(exist_ok=True)
DOIS={'port_phillip':'10.5061/dryad.cvdncjt4v','enhalus_kuroshio':'10.5061/dryad.50hf0'}
def fetch(url,limit=45_000_000):
    with U.urlopen(U.Request(url,headers={'User-Agent':'Tampa-public-reproductive-data/1.0','Accept-Encoding':'identity','Accept':'application/json, application/zip, */*'}),timeout=40) as r:
        data=r.read(limit+1)
    assert len(data)<=limit
    return data
def acquire(k,doi):
    res={'doi':doi,'files':[],'attempts':[]}
    api='https://datadryad.org/api/v2/datasets/'+P.quote('doi:'+doi,safe='')
    try:
        b=fetch(api,1_000_000);d=json.loads(b);(OUT/(k+'_metadata.json')).write_bytes(b)
        res['metadata_sha256']=hashlib.sha256(b).hexdigest();res['title']=d.get('title');res['dataset_links']=d.get('_links',{})
        href=d['_links']['stash:version']['href'];v='https://datadryad.org'+href if href.startswith('/') else href
        vv=json.loads(fetch(v,1_000_000));res['version_links']=vv.get('_links',{})
        f=vv.get('_links',{}).get('stash:files',{}).get('href')
        if not f:f=v+'/files'
        elif f.startswith('/'):f='https://datadryad.org'+f
        files=json.loads(fetch(f,3_000_000)).get('_embedded',{}).get('stash:files',[])
        res['files']=[{'path':x.get('path'),'size':x.get('size'),'links':x.get('_links',{})} for x in files]
        for i,x in enumerate(files):
            size=x.get('size') or 0
            link=x.get('_links',{}).get('stash:download',{}).get('href')
            if not link or size>25_000_000:continue
            if link.startswith('/'):link='https://datadryad.org'+link
            try:
                raw=fetch(link,25_000_000)
                name=Path(x.get('path') or ('file'+str(i))).name
                if raw.lstrip().startswith(b'<!DOCTYPE html') or raw.lstrip().startswith(b'<html'):raise ValueError('HTML response')
                (OUT/(k+'_'+str(i)+'_'+name)).write_bytes(raw)
                res['files'][i]['downloaded_sha256']=hashlib.sha256(raw).hexdigest()
                res['files'][i]['downloaded_bytes']=len(raw)
            except Exception as e:res['files'][i]['stop']=repr(e)
    except Exception as e:res['attempts'].append({'url':api,'stop':repr(e)})
    # Official public whole-dataset API fallback if no files acquired; no credential or bypass.
    if not any(x.get('downloaded_sha256') for x in res['files']):
        url=api+'/download'
        try:
            raw=fetch(url)
            z=zipfile.ZipFile(io.BytesIO(raw));assert len(z.namelist())>0
            (OUT/(k+'.zip')).write_bytes(raw)
            res['archive']={'sha256':hashlib.sha256(raw).hexdigest(),'members':z.namelist(),'bytes':len(raw)}
        except Exception as e:res['attempts'].append({'url':url,'stop':repr(e)})
    return k,res
if __name__=='__main__':
    with F.ThreadPoolExecutor(max_workers=2) as e:r=dict(e.map(lambda x:acquire(*x),DOIS.items()))
    (OUT/'manifest.json').write_text(json.dumps(r,indent=2)+'\n');print('SOURCE_JSON '+json.dumps(r))
