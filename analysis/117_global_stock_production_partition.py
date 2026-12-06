#!/usr/bin/env python3
"""Paired stock vs production compartment allocation."""
import collections as C, hashlib, importlib.util,json,math
from pathlib import Path
import numpy as np
sp=importlib.util.spec_from_file_location('src',Path(__file__).with_name('114_global_seagrass_929968_feasibility.py'))
m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('global_stock_production');O.mkdir(exist_ok=True)
SHA='84e067f41637bc1031ee64487b5cb634500d6507698f0b11c42d25a6985946a5'
def parse(raw):
    rr,k,header=m.tabular(raw)
    for name,prefix in [('ap','Seagr prod above dm'),('bp','Seagr prod below dm')]:
        h=[x for x in header['header'] if x.startswith(prefix+' [')]
        assert len(h)==1,h;k[name]=h[0]
    audit=C.Counter();seen=set();rows=[]
    for r in rr:
        vals=tuple(r.values());duplicate=vals in seen;seen.add(vals)
        z={n:m.parse_num(r[k[n]]) for n in ('ag','bg','ap','bp')}
        positive={n for n,x in z.items() if x is not None and x>0}
        audit['raw_rows']+=1
        if {'ag','bg'}<=positive:audit['paired_stock']+=1
        if {'ap','bp'}<=positive:audit['paired_production']+=1
        if len(positive)!=4:continue
        audit['four_positive_same_row']+=1
        lat,lon=m.parse_num(r[k['lat']]),m.parse_num(r[k['lon']])
        if lat is None or lon is None or not -90<=lat<=90 or not -180<=lon<=180:
            audit['invalid_coords']+=1;continue
        ref,gen,reg=[r[k[n]].strip() for n in ('ref','genus','region')]
        if not all([ref,gen,reg]):audit['missing_identity']+=1;continue
        if duplicate:audit['eligible_duplicate_extra']+=1
        a,b,p,q=[z[n] for n in ('ag','bg','ap','bp')]
        rows.append(dict(ref=ref,genus=gen,region=reg,loc=(lat,lon),duplicate=duplicate,
            d=math.log(b)-math.log(a)-math.log(q)+math.log(p),
            stock_bg=b/(a+b),production_bg=q/(p+q),ag_bp=math.log(a/p),bg_bp=math.log(b/q)))
    return rows,dict(audit),header
METRICS=('d','stock_bg','production_bg','ag_bp','bg_bp')
def group(rr):
    g=C.defaultdict(list)
    for r in rr:g[(r['ref'],r['genus'],r['loc'])].append(r)
    out=[]
    for key,z in sorted(g.items()):
        reg={r['region'] for r in z}
        out.append(dict(ref=key[0],genus=key[1],loc=key[2],region=next(iter(reg)) if len(reg)==1 else 'mixed_recorded',
            n=len(z),**{n:float(np.median([r[n] for r in z])) for n in METRICS}))
    return out
def stats(rr,bootstrap=False):
    if not rr:return {'locations':0,'references':0,'genera':0,'status':'NO_SUPPORT'}
    refs=C.defaultdict(list)
    for r in rr:refs[r['ref']].append(r)
    mat=np.array([[np.mean([x[n] for x in z]) for n in METRICS] for z in refs.values()])
    means=mat.mean(0);medians=np.median(mat,0)
    res={'locations':len(rr),'source_rows':sum(x['n'] for x in rr),'references':len(refs),
         'genera':len({x['genus'] for x in rr}),'genus_counts':dict(C.Counter(x['genus'] for x in rr)),
         'reference_equal_means':dict(zip(METRICS,means.tolist())),
         'reference_equal_medians':dict(zip(METRICS,medians.tolist())),
         'relative_apparent_stock_flux_ratio':float(np.exp(means[0])),
         'positive_references':int((mat[:,0]>0).sum()),
         'leave_one_ref_range_d':[float(x) for x in ([(mat[:,0].sum()-mat[:,0].max())/(len(mat)-1),(mat[:,0].sum()-mat[:,0].min())/(len(mat)-1)] if len(mat)>1 else [])]}
    gate=len(refs)>=10 and res['genera']>=3 and len(rr)>=30
    res['status']='estimated' if gate else 'descriptive_below_gate'
    if gate and bootstrap:
        rng=np.random.default_rng(117)
        v=mat[rng.integers(0,len(mat),(3999,len(mat)))].mean(1)
        res['conditional_ref_bootstrap_ci']={n:q for n,q in zip(METRICS,np.quantile(v,[.025,.975],axis=0).T.tolist())}
    return res
def main():
    raw=m.download();assert hashlib.sha256(raw).hexdigest()==SHA,hashlib.sha256(raw).hexdigest()
    rr,audit,header=parse(raw);out={}
    for d in (False,True):
        z=group([x for x in rr if d or not x['duplicate']])
        out[str(d)]={'global':stats(z,not d),'genus':{g:stats([x for x in z if x['genus']==g]) for g in sorted({x['genus'] for x in z})},
            'region':{g:stats([x for x in z if x['region']==g]) for g in sorted({x['region'] for x in z})},
            'leave_genus_out':{g:stats([x for x in z if x['genus']!=g]) for g in sorted({x['genus'] for x in z})}}
        if not d:(O/'locations.json').write_text(json.dumps(z,allow_nan=False,ensure_ascii=False)+'\n')
    data={'source_sha256':SHA,'audit':audit,'header':header,'panels':out,'limits':['Same-row positive paired stock and production, not verified same sampling season or measured residence time. Production units dry biomass per area per day. B/P apparent stock-to-flux days, not annual steady-state turnover. Reference strings not unique verified papers.','Reference-equal location means after medians of same-source rows, bootstrap conditional on observed reference groups and no independent regional inference. No causal reserve or resistance claim.']}
    (O/'results.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    print('STOCK_PRODUCTION_JSON '+json.dumps(data,allow_nan=False),flush=True)
if __name__=='__main__':main()
