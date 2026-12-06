#!/usr/bin/env python3
"""302: acquire published Harvey Seagrass tables and audit support before analysis.

No outcomes fitted. Each source is a version-1 BCO-DMO data file (CC BY 4.0).
Metadata direct links are resolved from publisher HTML when not already known.
"""
import collections as C,csv,datetime as D,hashlib,html,io,json,re,time,urllib.parse as P,urllib.request as U
from pathlib import Path
O=Path('harvey_source_audit');O.mkdir(exist_ok=True)
SPEC={
 'cover':('813480','seagrass_pct_cover.csv','https://datadocs.bco-dmo.org/dataset/813480/file/qAAoqMKfzKGRmV/seagrass_pct_cover.csv'),
 'biomass':('813722','biomass.csv','https://datadocs.bco-dmo.org/file/EKKyE6YFk3Xm4n/biomass.csv'),
 'infauna':('816622','infauna_concat.csv',None),
 'nekton':('813563','nekton.csv',None),
 'squidpop':('815393','squidpop.csv','https://datadocs.bco-dmo.org/dataset/815393/file/933joO6UYEjrw5/squidpop.csv')}
UA='Tampa ecological source verification/1.0'
def fetch(url,cap=8_000_000):
    with U.urlopen(U.Request(url,headers={'User-Agent':UA,'Accept-Encoding':'identity'}),timeout=22) as f:
        b=f.read(cap+1)
        if len(b)>cap:raise ValueError('size cap')
        return b,f.geturl().split('?')[0],str(f.headers.get('Content-Type',''))
def parse(b):
    txt=b.decode('utf-8-sig')
    if txt.lstrip().startswith(('<','{','[')):raise ValueError('not CSV')
    r=csv.DictReader(io.StringIO(txt))
    rows=list(r);h=r.fieldnames
    if not h or len(h)<4 or len(set(h))!=len(h) or len(rows)<5 or any(None in x for x in rows):raise ValueError('invalid rectangular CSV')
    return rows,h
def links(doc,fn):
    z=html.unescape(doc).replace(r'\/','/').replace(r'\u002F','/')
    out=[]
    for m in re.finditer(r'https?://[^"\'<>\s\\]+',z):
        u=m.group(0).rstrip('),;')
        try:
            p=P.urlsplit(u)
            if p.hostname in ('datadocs.bco-dmo.org','www.bco-dmo.org','data.bco-dmo.org') and P.unquote(p.path).endswith('/'+fn):out.append(u)
        except ValueError:pass
    return list(dict.fromkeys(out))
def acquire(k,s):
    ident,fn,known=s;attempts=[];candidates=[known] if known else []
    if not known:
        for host in ('https://www.bco-dmo.org','https://doi-demo.bco-dmo.org','https://osprey.bco-dmo.org'):
            u=f'{host}/dataset/{ident}'
            try:
                b,final,ct=fetch(u);ll=links(b.decode('utf-8','replace'),fn)
                attempts.append({'url':u,'status':'metadata','links':ll})
                candidates+=ll
                if ll:break
            except Exception as e:attempts.append({'url':u,'error':str(e)[:300]})
    # Probe public versioned ERDDAP endpoint as fallback, not assumed available.
    candidates.append(f'https://erddap.bco-dmo.org/erddap/tabledap/bcodmo_dataset_{ident}_v1.csv0')
    for u in dict.fromkeys(candidates):
        try:
            b,final,ct=fetch(u);a,h=parse(b)
            (O/f'{k}.csv').write_bytes(b)
            return a,h,{'status':'acquired','doi':f'10.26008/1912/bco-dmo.{ident}.1','requested_url':u,'final_url':final,'content_type':ct,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'rows':len(a),'attempts':attempts}
        except Exception as e:attempts.append({'url':u,'error':str(e)[:400]})
    return [],[],{'status':'unavailable','doi':f'10.26008/1912/bco-dmo.{ident}.1','attempts':attempts}
def ismiss(x):return x is None or str(x).strip().lower() in ('','na','nan','nd','null','n/a')
def audit(a,h):
    out={};fields=[]
    for k in h:
        if k in ('Weighed_By','Processed_By','Notes','QC'):continue
        v=[str(r[k]).strip() for r in a if not ismiss(r[k])]
        norm=re.sub(r'[^a-z0-9]','',k.lower())
        c=C.Counter(v)
        # Exact source field names retained. Do not guess join keys based on values.
        stats={'nonmissing':len(v),'unique':len(c),'examples':list(c)[:4]}
        if len(c)<=45:stats['levels']=dict(c)
        out[k]=stats
        if re.search('site|station|bay|location|date|year|month|day|rep|core|sample|lat|lon|treatment|habitat|impact',norm):fields.append(k)
    return {'header':h,'fields':out,'candidate_key_fields':fields,'first_row':{k:a[0][k] for k in h if k not in ('Weighed_By','Processed_By','Notes','QC')}}
def main():
    out={}
    for k,s in SPEC.items():
        a,h,z=acquire(k,s)
        if a:z|=audit(a,h)
        out[k]=z
        print('HARVEY_SOURCE '+k+' '+json.dumps({x:y for x,y in z.items() if x!='fields'},allow_nan=False),flush=True)
    data={'datasets':out,'limitations':['Acquisition audit only. Source bytes pinned by SHA256 on first acquisition; no unverified numerical data used. CSV download/ERDDAP may differ in formatting. Metadata dates: cover 2011–2018; biomass Nov 2017–Feb 2018; infauna Nov 2017–Nov 2018; squidpop Nov 2017–Dec 2018; nekton July–Aug 2018. Faunal/consumption datasets lack pre-Harvey baseline. No inferred crosswalk, site identity or time pairing; no storm effect or functional recovery estimate.','Congdon et al. (2019) doi:10.1002/lol2.10112 already established species-specific vegetation impacts. Patrick et al. (2020) doi:10.1007/s12237-019-00690-3 and Correia et al. (2024) doi:10.1007/s12237-023-01276-w already discuss differential ecosystem-component responses. Do not claim novelty for those results.']}
    (O/'audit.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    print('HARVEY_AUDIT_JSON '+json.dumps(data,allow_nan=False),flush=True)
if __name__=='__main__':main()
