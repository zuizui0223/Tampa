#!/usr/bin/env python3
"""Discover the public SeagrassNet export workflow using publicly served HTML/JS.
No authentication, hidden data access, or private endpoint guessing."""
import json,hashlib,re,urllib.request as U,urllib.parse as P
from html.parser import HTMLParser
from pathlib import Path
O=Path('sgn_global_portal');O.mkdir(exist_ok=True)
URL='https://www.seagrassnet.org/download'
def get(u,cap=10_000_000):
    with U.urlopen(U.Request(u,headers={'User-Agent':'Mozilla/5.0 (compatible; SeagrassResearch/1.0)','Accept-Encoding':'identity'}),timeout=35) as f:
        b=f.read(cap+1);assert len(b)<=cap
        return b,f.url,f.headers.get('Content-Type')
class Parser(HTMLParser):
    def __init__(self):super().__init__();self.scripts=[];self.links=[];self.inputs=[];self.forms=[];self.buttons=[]
    def handle_starttag(self,tag,attrs):
        a=dict(attrs)
        if tag=='script' and a.get('src'):self.scripts.append(a['src'])
        if tag=='link' and a.get('as')=='script' and a.get('href'):self.scripts.append(a['href'])
        if tag=='a' and a.get('href'):self.links.append(a['href'])
        if tag=='input':self.inputs.append(a)
        if tag=='form':self.forms.append(a)
        if tag=='button':self.buttons.append(a)
def sha(b):return hashlib.sha256(b).hexdigest()
r={'url':URL,'sources':[]}
try:
    b,end,ct=get(URL);(O/'download.html').write_bytes(b);s=b.decode('utf-8',errors='strict')
    p=Parser();p.feed(s);r.update(bytes=len(b),sha256=sha(b),final=end,content_type=ct,inputs=p.inputs[:5],forms=p.forms[:5],buttons=p.buttons[:5],scripts=p.scripts,public_site_id_count=len(set(re.findall(r'site_[0-9a-f]{32}',s))),site_id_examples=sorted(set(re.findall(r'site_[0-9a-f]{32}',s)))[:8])
    # Only scripts linked by the public download page, same-origin. Preserve exact bytes.
    for i,x in enumerate(dict.fromkeys(p.scripts)):
        u=P.urljoin(end,x)
        if P.urlparse(u).hostname!=P.urlparse(end).hostname:continue
        a={'url':u};r['sources'].append(a)
        try:
            raw,_,ct=get(u);(O/('script_'+str(i)+'.js')).write_bytes(raw)
            t=raw.decode('utf-8',errors='replace');a.update(bytes=len(raw),sha256=sha(raw),file='script_'+str(i)+'.js')
            # Relevant public UI request and download handler snippets, not secrets.
            hits=[]
            for m in re.finditer(r'(?i)(?:/api/[a-z0-9_/\-]+|download(?:Data|Csv|CSV|Zip|ZIP|Excel)|export(?:Data|Csv|CSV|Zip|ZIP)|createObjectURL|selectedSiteIds|download\?site=)',t):
                context=t[max(0,m.start()-180):m.end()+220]
                if len(hits)<28 and context not in hits:hits.append(context)
            if hits:a['handler_snippets']=hits
        except Exception as e:a['stop']=repr(e)
    r['status']='PAGE_ACQUIRED'
except Exception as e:r.update(status='STOP',reason=repr(e))
(O/'manifest.json').write_text(json.dumps(r,indent=2,ensure_ascii=False)+'\n')
print('PORTAL_JSON '+json.dumps(r,ensure_ascii=False))
