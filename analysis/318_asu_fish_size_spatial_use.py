#!/usr/bin/env python3
"""318: exact within-landscape/month comparison of standardized fish lengths.
Source: Yarnall et al. (2023), BCO-DMO 891686.1, 891779.1, 891652.1, CC BY 4.0.
"""
import collections as C,csv,datetime as D,hashlib,io,itertools,json,math,urllib.request as U
from pathlib import Path
import numpy as np
from openpyxl import load_workbook
O=Path('asu_fish_size');O.mkdir(exist_ok=True)
SOURCES={
'length':('891686','https://datadocs.bco-dmo.org/dataset/891686/file/A8m8MoXhVk7Gxz/asufrag_didson_fish_zscore.csv','60e8b653897024e63b5d8c2805718654'),
'count':('891779','https://datadocs.bco-dmo.org/dataset/891779/file/N7870JESMjKmpp/asufrag_didsonfishcpue.csv',None),
'canopy':('891652','https://datadocs.bco-dmo.org/dataset/891652/file/XYM7M14TONR8mY/asu_frag_landscape_complexity.csv',None)}
def get(url):
    with U.urlopen(U.Request(url,headers={'User-Agent':'Ecological reproducibility audit','Accept-Encoding':'identity'}),timeout=60) as r:b=r.read(8_000_001)
    assert len(b)<=8_000_000
    return b
def src(k):
    n,u,h=SOURCES[k];b=get(u)
    if h:assert hashlib.md5(b).hexdigest()==h,(k,'published checksum mismatch',hashlib.md5(b).hexdigest())
    r=csv.DictReader(io.StringIO(b.decode('utf-8-sig')));a=list(r)
    assert r.fieldnames and len(set(r.fieldnames))==len(r.fieldnames) and all(None not in z and all(v is not None for v in z.values()) for z in a)
    return a,{'doi':'10.26008/1912/bco-dmo.'+n+'.1','rows':len(a),'columns':r.fieldnames,'sha256':hashlib.sha256(b).hexdigest(),'md5':hashlib.md5(b).hexdigest()}
def fnum(x):
    try:
        x=float(x)
        return x if math.isfinite(x) else None
    except (TypeError,ValueError):return None
def month(s):
    a=s.strip().lower()
    if a in ('7','07','july','jul'):return 'July'
    if a in ('9','09','september','sep','sept'):return 'September'
    if a in ('10','october','oct'):return 'October'
    try:
        d=D.date.fromisoformat(s[:10]);return d.strftime('%B')
    except ValueError:pass
    for fmt in ('%m/%d/%Y','%m/%d/%y','%Y-%m-%d','%d-%b-%Y'):
        try:return D.datetime.strptime(s,fmt).strftime('%B')
        except ValueError:pass
    return a
def mean(z):return float(np.mean(z))
def summarize(v):
    if not v:return {'n':0,'status':'STOP_no_support'}
    a=np.array([r['difference'] for r in v]);assert len({r['site'] for r in v})==len(a)
    mu=mean(a);rng=np.random.default_rng(318)
    ci=np.quantile(np.mean(rng.choice(a,(9999,len(a)),replace=True),axis=1),[.025,.975]).tolist()
    return {'n':len(a),'adequate':len(a)>=10,'mean_difference':mu,'median_difference':float(np.median(a)),
        'positive':int((a>0).sum()),'negative':int((a<0).sum()),'zero':int((a==0).sum()),
        'bootstrap95_conditional_landscape':ci,'leave_one_range':[float((a.sum()-a.max())/(len(a)-1)),float((a.sum()-a.min())/(len(a)-1))] if len(a)>1 else None,
        'mean_LP':mean([r['LP'] for r in v]),'mean_matrix':mean([r['matrix'] for r in v])}
def length(a):
    need={'Site_ID','Per_cov','Frag','Sample_ID','Frame_ID','L_z','Month','Class_ID','Frame','Reader'}
    assert need<=set(a[0]),need-set(a[0])
    q=C.Counter();frames=C.defaultdict(list);sample_meta=C.defaultdict(set)
    for r in a:
        site=r['Site_ID'].strip();m=month(r['Month']);cl=r['Class_ID'].strip().upper()
        cv,fr=fnum(r['Per_cov']),fnum(r['Frag']);fid=r['Frame_ID'].strip();sid=r['Sample_ID'].strip();rd=r['Reader'].strip()
        if not all((site,fid,sid,rd)) or cl not in ('LP','NP','IP') or m not in ('July','September') or cv is None or fr is None:q['invalid_or_outside_metadata']+=1;continue
        key=(site,m,cl,cv,fr);sample_meta[sid].add(key)
        y=fnum(r['L_z'])
        if y is None:q['missing_size']+=1;continue
        frames[(sid,rd,fid)].append(y)
    assert all(len(v)==1 for v in sample_meta.values()),'sample metadata conflicts'
    ss=C.defaultdict(list)
    for (s,r,f),v in frames.items():
        if len(set(v))>1:q['conflicting_reader_frames']+=1;continue
        q['identical_duplicate_rows']+=len(v)-1
        ss[(s,r)].append(v[0])
    q.update(valid_reader_sample=len(ss),valid_reader_frames=sum(map(len,ss.values())),valid_sample_ids=len({s for s,r in ss}))
    return ss,{s:next(iter(v)) for s,v in sample_meta.items()},dict(q)
def contrasts(ss,meta,k,common=True):
    # equal frames within reader/sample; equal samples for same reader/site/month/class.
    b=C.defaultdict(lambda:C.defaultdict(list));t={}
    for (s,r),v in ss.items():
        if len(v)<k:continue
        site,m,cl,c,f=meta[s];t[(site,m)]=(c,f);b[(site,m,cl)][r].append(mean(v))
    out={}
    for m in ('July','September'):
        for mat in ('NP','IP'):
            rows=[]
            for site,mm in sorted(t):
                if mm!=m:continue
                u=b[(site,m,'LP')];v=b[(site,m,mat)]
                if not u or not v:continue
                rset=sorted(set(u)&set(v))
                if common:
                    if not rset:continue
                    L=mean([mean(u[r]) for r in rset]);M=mean([mean(v[r]) for r in rset])
                else:L=mean([mean(x) for x in u.values()]);M=mean([mean(x) for x in v.values()])
                c,f=t[(site,m)];rows.append({'site':site,'month':m,'matrix_class':mat,'cover':c,'percolation':f,'LP':L,'matrix':M,'difference':L-M,'common_readers':len(rset)})
            out[m+'_'+mat]=rows
    return out
def canopy(a):
    need={'Site_ID','Cell_coord','Date_collected','Height'}
    assert need<=set(a[0]),need-set(a[0])
    g=C.defaultdict(list)
    for r in a:
        h=fnum(r['Height']);site=r['Site_ID'].strip();cell=r['Cell_coord'].strip();m=month(r['Date_collected'])
        if h is not None and h>0 and site and cell and m in ('July','September'):g[site,m,cell].append(h)
    z=C.defaultdict(list)
    for (s,m,c),v in g.items():z[s,m].append(mean(v))
    return {k:float(np.median(v)) for k,v in z.items() if len(v)>=3},{'site_months':len(z),'eligible_site_months':sum(len(v)>=3 for v in z.values()),'cells':len(g),'months':dict(C.Counter(k[1] for k in z))}
def regression(rows,h):
    v=[r|{'height':h[r['site'],r['month']]} for r in rows if (r['site'],r['month']) in h];n=len(v)
    if n<15:return {'status':'STOP_support','n':n}
    x=np.array([[math.log(r['height']),r['cover'],r['percolation']] for r in v]);sd=x.std(0)
    if min(sd)<1e-10:return {'status':'STOP_constant','n':n}
    X=np.column_stack([np.ones(n),(x-x.mean(0))/sd]);y=np.array([r['difference'] for r in v])
    if np.linalg.matrix_rank(X)<4 or n-4<8:return {'status':'STOP_rank','n':n}
    beta=np.linalg.lstsq(X,y,rcond=None)[0];loo=[]
    for i in range(n):
        z=np.arange(n)!=i
        if np.linalg.matrix_rank(X[z])==4:loo.append(np.linalg.lstsq(X[z],y[z],rcond=None)[0][1:])
    return {'status':'estimated','n':n,'coefficients':dict(zip(('height','cover','percolation'),beta[1:].tolist())),'leave_landscape_out':{k:[float(min(a)),float(max(a))] for k,a in zip(('height','cover','percolation'),np.array(loo).T)},'height_mm_range':[min(r['height'] for r in v),max(r['height'] for r in v)]}
def zanzibar():
    u='https://raw.githubusercontent.com/project-seagrass/SeagrassFish/50e61a57384010997f6a282debe67ea651ec6568/Data/BRUV.xlsx'
    b=get(u);blob=hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest();assert blob=='1130c59ad8e05924e5de53a0b061a76697786af7'
    w=load_workbook(io.BytesIO(b),read_only=True,data_only=True);out=[]
    for s in w:
        # Preserve only labels of the first rows and possible size-column labels; no actual observation records.
        first=list(itertools.islice(s.values,4));headers=[]
        for j,row in enumerate(first):
            if j==0 or any(isinstance(x,str) and any(k in x.lower() for k in ('length','size','maxn','species','family','sample','plot','site')) for x in row):
                headers.append({'row':j+1,'labels':[str(x)[:120] for x in row if isinstance(x,str)][:35]})
        out.append({'sheet':s.title,'rows':s.max_row,'columns':s.max_column,'candidate_headers':headers})
    w.close();return {'blob':blob,'sheets':out}
def main():
    out={'sources':{},'status':'started','panels':{}}
    def save():(O/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    try:out['zanzibar_workbook_audit']=zanzibar()
    except Exception as e:out['zanzibar_workbook_audit']={'error':repr(e)}
    for k in SOURCES:
        try:
            a,m=src(k);out['sources'][k]=m
            if k=='length':L=a
            elif k=='canopy':H=a
            else:N=a
        except Exception as e:out['sources'][k]={'error':repr(e)}
        save()
    print('ASU_SOURCE '+json.dumps({'sources':out['sources'],'zanzibar_workbook_audit':out['zanzibar_workbook_audit']},allow_nan=False),flush=True)
    if 'length' not in out['sources'] or 'error' in out['sources']['length']:
        out['status']='STOP_length_source';save();print('ASU_JSON '+json.dumps(out,allow_nan=False),flush=True);return
    ss,meta,q=length(L);out['size_audit']=q
    h={}
    if 'error' not in out['sources']['canopy']:
        h,ha=canopy(H);out['height_audit']=ha
    if 'error' not in out['sources']['count']:
        # No inferred fish abundance: metadata/sample overlap only.
        keys={r['Sample_ID'].strip() for r in N if 'Sample_ID' in r and r['Sample_ID'].strip()}
        out['count_audit']={'count_sample_ids':len(keys),'length_sample_ids':len(meta),'shared_sample_ids':len(keys&set(meta)),'count_fields':out['sources']['count']['columns']}
    for k,common in [(3,True),(5,True),(3,False)]:
        rows=contrasts(ss,meta,k,common)
        out['panels'][str((k,common))]={lab:{'size_contrast':summarize(v),'canopy_association':regression(v,h),'landscape_rows':v} for lab,v in rows.items()}
    out['status']='EXECUTED';out['limits']=['Frame-level standardized mean lengths, not absolute lengths or unique individuals. Same reader/site/month comparison not necessarily same day or tide. Conditional on valid fish size observations. July pre-Florence, September uncertain storm effects.','Canopy measurement is landscape-month, not exact sonar position. No direct shoot gap or predator measurements. Contrasts and regressions are descriptive, small landscape panel, no causal body-size selection proof.']
    save();print('ASU_JSON '+json.dumps(out,allow_nan=False),flush=True)
if __name__=='__main__':main()
