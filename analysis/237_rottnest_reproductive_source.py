#!/usr/bin/env python3
"""Acquire same-study flowering, fruit production and recruitment; preserve source bytes and grain."""
import csv,hashlib,io,json,urllib.request as U
from pathlib import Path
O=Path('rottnest_reproduction');O.mkdir(exist_ok=True)
RECORD=6857146
def get(u,lim):
    with U.urlopen(U.Request(u,headers={'User-Agent':'Tampa-reproductive-data/1.0','Accept-Encoding':'identity'}),timeout=45) as f:b=f.read(lim+1)
    assert len(b)<=lim
    return b
def main():
    raw=get('https://zenodo.org/api/records/'+str(RECORD),3_000_000)
    j=json.loads(raw);assert 'Flowering, seed production, predation and recruitment of Posidonia australis'.lower() in j['metadata']['title'].lower()
    (O/'metadata.json').write_bytes(raw);result={'record':RECORD,'title':j['metadata']['title'],'doi':j['metadata'].get('doi',j.get('doi')),'files':[]}
    for f in j['files']:
        n=f['key'];r={'name':n,'checksum':f['checksum'],'bytes':f['size']};result['files'].append(r)
        if f['size']>2_000_000 or not n.lower().endswith(('.csv','.txt','.md')):continue
        b=get(f['links']['self'],2_000_000);assert len(b)==f['size']
        algo,chk=f['checksum'].split(':',1);assert hashlib.new(algo,b).hexdigest()==chk
        (O/Path(n).name).write_bytes(b);r['sha256']=hashlib.sha256(b).hexdigest()
        try:s=b.decode('utf-8-sig');r['encoding']='utf-8-sig'
        except UnicodeDecodeError:s=b.decode('mac_roman');r['encoding']='mac_roman'
        if n.lower().endswith('.csv'):
            rows=list(csv.reader(io.StringIO(s)));r['rows_including_header']=len(rows);r['widths']=sorted(set(map(len,rows)));r['first_rows']=[x[:25] for x in rows[:7]];r['last_rows']=[x[:25] for x in rows[-3:]]
        else:r['readme']=s[:12000]
    (O/'manifest.json').write_text(json.dumps(result,indent=2)+'\n')
    print('ROTTNEST_SOURCE '+json.dumps(result))
if __name__=='__main__':main()
