#!/usr/bin/env python3
"""Acquire publicly linked original tables for reproductive exposure across the eastern Pacific.
Preserve original bytes; no access bypass or invented missing observations."""
import collections as C, concurrent.futures as F, csv, hashlib, io, json, urllib.request as U, urllib.parse as P
from pathlib import Path
import openpyxl
O=Path('pacific_reproduction');O.mkdir(exist_ok=True)
SOURCES={
 'density':('879764','g77yODAcmvXQBJ','shoot_density.csv','6ab64b348a29e8bf323f210216709604'),
 'disease':('879780','A88rzXBSnW3Egl','disease_metrics.csv',None),
 'shoot':('878857','nGGl0mvsm05pKg','shoot_metrics.csv',None)}
def fetch(u,cap=15_000_000):
    with U.urlopen(U.Request(u,headers={'User-Agent':'Tampa-seagrass-research/1.0','Accept-Encoding':'identity'}),timeout=35) as f:
        b=f.read(cap+1);assert len(b)<=cap
        return b
def md5(b):return hashlib.md5(b).hexdigest()
def sha(b):return hashlib.sha256(b).hexdigest()
def get(item):
    k,(id,token,name,expected)=item;r={'dataset_id':id,'name':name,'attempts':[]}
    urls=['https://datadocs.bco-dmo.org/dataset/'+id+'/file/'+token+'/'+name]
    # Provider ERDDAP archive is an official alternative to the original public download.
    for prefix in ['https://erddap.bco-dmo.org/erddap/files/bcodmo_dataset_'+id+'/', 'https://erddap.bco-dmo.org/erddap/files/bcodmo_dataset_'+id+'_v1/']:
        urls.append(prefix+name)
    for u in urls:
        a={'url':u};r['attempts'].append(a)
        try:
            b=fetch(u);s=b.decode('utf-8-sig');assert not s.lstrip().startswith('<')
            lines=s.splitlines();comments=[x for x in lines if x.startswith('#')]
            rows=list(csv.reader(io.StringIO('\n'.join(x for x in lines if not x.startswith('#')))))
            rows=[x for x in rows if x and any(y.strip() for y in x)]
            h=rows[0];assert len(h)>10 and 'Region' in h and 'Transect' in h,(h[:25],len(h))
            assert all(len(x)==len(h) for x in rows[1:])
            if expected:assert md5(b)==expected,('publisher MD5 mismatch',md5(b))
            (O/name).write_bytes(b)
            r.update(status='ACQUIRED',bytes=len(b),sha256=sha(b),md5=md5(b),header=h,rows=len(rows)-1,first=rows[1:4],comments=comments[:4])
            break
        except Exception as e:a['STOP']=repr(e)
    else:r['status']='STOP'
    return k,r
def murphy():
    r={'doi':'10.5281/zenodo.14156805','files':[]}
    try:
        b=fetch('https://zenodo.org/api/records/14156805',3_000_000);z=json.loads(b)
        assert 'predation' in z['metadata']['title'].lower()
        (O/'murphy_zenodo_metadata.json').write_bytes(b);r['title']=z['metadata']['title']
        for f in z['files']:
            n=f['key'];a={'name':n,'size':f['size'],'checksum':f['checksum']};r['files'].append(a)
            if f['size']>10_000_000 or not n.lower().endswith(('.xlsx','.csv','.r','.md','.zip','.txt')):continue
            try:
                raw=fetch(f['links']['self']);alg,h=f['checksum'].split(':',1)
                assert len(raw)==f['size'] and hashlib.new(alg,raw).hexdigest()==h
                (O/('murphy_'+Path(n).name)).write_bytes(raw);a['sha256']=sha(raw)
                if n.lower().endswith('.xlsx'):
                    w=openpyxl.load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
                    a['sheets']={}
                    for s in w:
                        rows=[x for x in s.values if any(y is not None for y in x)]
                        a['sheets'][s.title]={'rows':len(rows),'preview':[[str(y) if y is not None else None for y in x] for x in rows[:5]]}
            except Exception as e:a['STOP']=repr(e)
    except Exception as e:r['STOP']=repr(e)
    return r
def main():
    with F.ThreadPoolExecutor(max_workers=4) as e:
        f=e.submit(murphy);r=dict(e.map(get,SOURCES.items()));r['murphy']=f.result()
    (O/'manifest.json').write_text(json.dumps(r,indent=2)+'\n');print('PACIFIC_SOURCE '+json.dumps(r))
if __name__=='__main__':main()
