#!/usr/bin/env python3
"""305: within-trial bait-status and habitat-code contrast, no inferred natural mortality.
The CSV code semantics must be checked against the provider's metadata before
interpreting an A record as consumption. Primary calculation uses raw labels.
"""
import collections as C,datetime as D,html,html.parser,importlib.util,itertools,json,math,re
from pathlib import Path
import numpy as np
sp=importlib.util.spec_from_file_location('m303',Path(__file__).with_name('303_harvey_core_structure.py'));m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('harvey_bait_habitat');O.mkdir(exist_ok=True)
class Text(html.parser.HTMLParser):
    def __init__(self):super().__init__(convert_charrefs=True);self.a=[]
    def handle_data(self,s):
        if s.strip():self.a.append(s.strip())
def metadata():
    out=[]
    for url in ('https://www.bco-dmo.org/dataset/815393/description','https://www.bco-dmo.org/dataset/815393'):
        try:
            b,_,_=m.m.fetch(url);p=Text();p.feed(b.decode('utf-8','replace'));s=' '.join(p.a)
            # Include relevant context snippets, not entire page or signed links.
            a=[]
            for pat in (r'PA_Squidpop_1',r'Squidpop_cover_1',r'absence',r'presence',r'bait',r'bare',r'Thalassia',r'Halodule',r'squidpop'):
                for hit in list(re.finditer(pat,s,re.I))[:6]:
                    t=re.sub(r'https?://\S+','[URL omitted]',s[max(0,hit.start()-100):hit.end()+240])
                    if t not in a:a.append(t)
            out.append({'url':url,'snippets':a[:36]})
        except Exception as e:out.append({'url':url,'status':'unavailable','error_type':type(e).__name__})
    return out
def duration(a,b):
    try:
        t0=D.datetime.strptime(a.strip(),'%H:%M');t1=D.datetime.strptime(b.strip(),'%H:%M')
        t=(t1-t0).total_seconds()/60
        return t if 0<t<=360 else None
    except (ValueError,AttributeError):return None
def trials(a):
    # Unique site/date/start/end trial key; missing time not used in main.
    g=C.defaultdict(list);qc=C.Counter();codes=C.Counter();status=C.Counter()
    for r in a:
        s=m.site(r['Site_ID']);d=m.date(r['Date'])
        if s is None or d is None:qc['bad_key']+=1;continue
        t=duration(r['Squidpop_start_time'],r['Squidpop_end_time'])
        key=(s,d.isoformat(),r['Squidpop_start_time'],r['Squidpop_end_time'])
        z=[]
        for i in range(1,11):
            pa=r[f'PA_Squidpop_{i}'].strip().upper();hab=r[f'Squidpop_cover_{i}'].strip().upper()
            if pa not in ('P','A'):
                qc['bait_missing_or_nonPA']+=1;continue
            status[pa]+=1;codes[hab]+=1
            if m.m.ismiss(hab):continue
            z.append((hab,int(pa=='A')))
        g[key].append({'site':s,'date':d.isoformat(),'duration_min':t,'coded':z})
    qc['duplicate_trial_keys']=sum(len(z)>1 for z in g.values())
    return [z[0] for z in g.values() if len(z)==1],dict(qc),dict(codes),dict(status)
def contrast(z,first,second,require_duration=True):
    out=[]
    for r in z:
        if require_duration and r['duration_min'] is None:continue
        a=[y for k,y in r['coded'] if k in first];b=[y for k,y in r['coded'] if k in second]
        if not a or not b:continue
        out.append({'site':r['site'],'date':r['date'],'duration_min':r['duration_min'],'first_n':len(a),'second_n':len(b),'first_A_rate':float(np.mean(a)),'second_A_rate':float(np.mean(b)),'delta':float(np.mean(a)-np.mean(b))})
    return out
def stats(a):
    g=m.group(a,lambda r:r['site'])
    if not a:return {'status':'no_mixed_trial'}
    z=np.array([np.mean([r['delta'] for r in v]) for v in g.values()]);obs=float(z.mean())
    o={'trials':len(a),'sites':len(g),'first_baits':sum(r['first_n'] for r in a),'second_baits':sum(r['second_n'] for r in a),'equal_site_A_rate_difference':obs,'site_differences':dict(zip(g,z.tolist())),'ledger':a,
      'positive_sites':int((z>0).sum()),'negative_sites':int((z<0).sum())}
    if len(g)<5:return o|{'status':'insufficient_site_support'}
    if len(g)<=12:S=np.array(list(itertools.product((-1.,1.),repeat=len(g))))
    else:S=np.random.default_rng(305).choice([-1.,1.],size=(3999,len(g)))
    d=(S*z[None,:]).mean(1)
    return o|{'status':'estimated','conditional_two_sided_p':float((1+sum(abs(d)>=abs(obs)-1e-12))/(len(d)+1)),'leave_site_out':{k:float(np.delete(z,i).mean()) for i,k in enumerate(g)},'reference_draws':len(d)}
def main():
    # Re-fetch only squidpop CSV with the verified hash.
    u,h,n=m.PIN['squidpop'];b,_,_=m.m.fetch(u)
    import hashlib
    assert hashlib.sha256(b).hexdigest()==h
    a,f=m.m.parse(b);assert len(a)==n
    z,q,c,p=trials(a)
    d={}
    for name,x,y in [('Tt_vs_BA',{'TT'},{'BA'}),('known_grass_vs_BA',{'TT','HW','HW;TT','TT;HW','SF','TT;SF','HW;SF'},{'BA'}),('Hw_vs_Tt',{'HW'},{'TT'})]:
        d[name]={'known_duration':stats(contrast(z,x,y,True)),'all_times':stats(contrast(z,x,y,False))}
    out={'source_sha256':h,'audit':{'raw_rows':len(a),'unique_trials':len(z),'trials_any_coded_habitat':sum(bool(r['coded']) for r in z),'trials_known_duration':sum(r['duration_min'] is not None for r in z),'status_counts':p,'habitat_code_counts':c,'exclusions':q},'provider_metadata':metadata(),'contrasts':d,
         'limits':['Raw A vs P status endpoint, Tt/Hw/BA habitat codes; interpret as bait absence/plant identity only after provider metadata confirms definitions. Not actual mortality or predation on seagrass-associated fauna. Primary same-trial Tt vs BA with both habitats and recorded valid times; equal site then trial weight; no pooling habitats with unknown or mixed algae. Secondary known grass vs BA and Hw vs Tt; all-time sensitivity changes support. Site-level sign flips conditional on exchangeability/symmetry, not randomized habitats or independent sites. No pre-Harvey bait baseline or proof of recovery. No main/manuscript changes.']}
    (O/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('HARVEY_BAIT_JSON '+json.dumps(out,allow_nan=False),flush=True)
if __name__=='__main__':main()
