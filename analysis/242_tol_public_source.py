#!/usr/bin/env python3
"""Try only official public landing URLs; preserve audit and any explicit downloadable table."""
import json,hashlib,urllib.request as U,urllib.parse as P,re
from html.parser import HTMLParser
from pathlib import Path
O=Path('tol_source');O.mkdir(exist_ok=True)
URLS=['https://doi.org/10.25903/5f1787ea11e4b','https://researchdata.jcu.edu.au//published/58fba451d1ea836a9c68e87ff2400423']
class Links(HTMLParser):
    def __init__(self):super().__init__();self.urls=[]
    def handle_starttag(self,tag,attrs):
        if tag=='a':
            d=dict(attrs)
            if d.get('href'):self.urls.append(d['href'])
def fetch(u,cap=5000000):
    with U.urlopen(U.Request(u,headers={'User-Agent':'Tampa-research/1.0','Accept-Encoding':'identity'}),timeout=30) as f:
        b=f.read(cap+1);assert len(b)<=cap
        return b,f.url,f.headers.get('Content-Type')
r={'doi':'10.25903/5f1787ea11e4b','attempts':[],'files':[]}
seen=set()
for i,u in enumerate(URLS):
    z={'url':u};r['attempts'].append(z)
    try:
        b,end,ct=fetch(u);z.update(final_url=end,content_type=ct,sha256=hashlib.sha256(b).hexdigest(),bytes=len(b))
        p=Links();p.feed(b.decode('utf-8',errors='replace'));links=[P.urljoin(end,x) for x in p.urls]
        z['explicit_data_links']=[x for x in links if P.urlparse(x).scheme=='https' and (re.search(r'\.(csv|tsv|xlsx?|zip)(?:$|\?)',x,re.I) or ('download' in P.urlparse(x).path.lower() and 'researchdata.jcu.edu.au' in P.urlparse(x).netloc))]
        (O/('landing_'+str(i)+'.html')).write_bytes(b)
        for v in z['explicit_data_links'][:5]:
            if v in seen:continue
            seen.add(v);a={'url':v};r['files'].append(a)
            try:
                raw,final,ct=fetch(v);assert not raw.lstrip().lower().startswith((b'<html',b'<!doctype',b'<?xml'))
                assert raw.startswith(b'PK') or (b',' in raw[:1000] and b'\n' in raw[:1000]) or (b'\t' in raw[:1000] and b'\n' in raw[:1000])
                (O/('data_'+str(len(r['files']))+'.bin')).write_bytes(raw)
                a.update(state='ACQUIRED_UNVALIDATED',bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),content_type=ct)
            except Exception as e:a.update(state='STOP',reason=repr(e))
    except Exception as e:z.update(state='STOP',reason=repr(e))
r['state']='ACQUIRED_UNVALIDATED' if any(x.get('state')=='ACQUIRED_UNVALIDATED' for x in r['files']) else 'NO_RAW_DATA'
(O/'manifest.json').write_text(json.dumps(r,indent=2)+'\n');print('TOL_SOURCE '+json.dumps(r))
