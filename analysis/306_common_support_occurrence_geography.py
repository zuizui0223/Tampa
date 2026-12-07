#!/usr/bin/env python3
"""Compare historical and modern occurrence configuration on common recorded-cell support."""
import collections as C,importlib.util,json,math
from pathlib import Path
import numpy as np
p=Path(__file__).with_name('305_historical_point_range.py')
spec=importlib.util.spec_from_file_location('historical305',p)
h=importlib.util.module_from_spec(spec);spec.loader.exec_module(h)
m=h.m
O=Path('common_support_occurrence');O.mkdir(exist_ok=True)
HIST_SHA='d85b5ebc22397763ebca9eac342c00a7bb7c99bfcb014dd1016efedf754a7f8d'
MOD_SHA='49c0d1c809030caa55cfe245a485feccdbaeeab203a5fb89cceecf3644fa5ff1'
def cellrows_old(a,unc=True,explicit=False):
    status=a.occurrenceStatus.fillna('').astype(str).str.strip().str.lower()
    s=a.year.between(1990,2018)&(a.year==np.floor(a.year))
    for f in h.FLAGS[:2]:s&=a[f].notna()&(a[f]!=-1)
    s&=(status=='present') if explicit else status.isin(['','present'])
    if unc:s&=a.coordinateUncertaintyInMeters.between(0,1000)
    x=a.loc[s,['acceptedName','region','cx','cy']].drop_duplicates()
    d={(str(sp),str(r),int(cx),int(cy)) for sp,r,cx,cy in x.itertuples(index=False,name=None)}
    return d,{'records':int(s.sum()),'status_counts':{str(k):int(v) for k,v in status[s].value_counts().items()},'cells':len(d)}
def cellrows_new(a):
    d=set();n=0
    for x in a:
        if x['year']<2019 or not x['status_explicit'] or x['unc'] is None or not 0<=x['unc']<=1000:continue
        d.add((x['species'],x['region'],*x['cell']));n+=1
    return d,{'records':n,'cells':len(d)}
def common_support(a,b):
    a=set(a);b=set(b)
    while True:
        species={x[0] for x in a}&{x[0] for x in b}
        regions={x[1] for x in a}&{x[1] for x in b}
        aa={x for x in a if x[0] in species and x[1] in regions}
        bb={x for x in b if x[0] in species and x[1] in regions}
        if len(aa)==len(a) and len(bb)==len(b):return aa,bb
        a,b=aa,bb
def support(a):
    sp={x[0] for x in a};rr={x[1] for x in a}
    cell={x[1:] for x in a};inc={(x[0],x[1]) for x in a}
    return {'species':len(sp),'regions':len(rr),'pooled_cells':len(cell),'species_region_cells':len(a),'incidences':len(inc)}
def cellindex(a):
    d=C.defaultdict(set)
    for _,r,x,y in a:d[r].add((x,y))
    return d
def paired_sample(a,b,seed):
    ia,ib=cellindex(a),cellindex(b)
    assert ia.keys()==ib.keys()
    rng=np.random.default_rng(seed);ss=[]
    for d in (ia,ib):
        sel=set()
        for r in sorted(ia):
            z=sorted(d[r]);k=min(len(ia[r]),len(ib[r]))
            ix=rng.choice(len(z),size=k,replace=False)
            sel.update((r,*z[int(i)]) for i in ix)
        ss.append(sel)
    aa={x for x in a if x[1:] in ss[0]};bb={x for x in b if x[1:] in ss[1]}
    assert len(ss[0])==len(ss[1])
    for r in ia:
        assert sum(x[0]==r for x in ss[0])==sum(x[0]==r for x in ss[1])
    return aa,bb
def incidence(a):
    d=C.defaultdict(set)
    for s,r,_,_ in a:d[s].add(r)
    return dict(d)
def evaluate(a,b,reg):
    z=m.fixed_panel(incidence(a),reg)
    y=m.fixed_panel(incidence(b),reg)
    j=m.common(z,y)
    if j is not None:
        j={'species':j['species'],'genera':j['genera'],'historical_ratio':j['mapped_ratio'],'modern_ratio':j['point_ratio'],
           'log_ratio_difference':math.log(j['mapped_ratio']/j['point_ratio']),
           'adequate_support':j['species']>=10 and j['genera']>=5}
    return {'historical_support':support(a),'modern_support':support(b),
        'historical':z,'modern':y,'common_scored':j}
def slim(z):
    return {**z,'historical':{k:v for k,v in z['historical'].items() if k!='rows'},'modern':{k:v for k,v in z['modern'].items() if k!='rows'}}
def series(a,b,reg,label,nseed):
    aa,bb=common_support(a,b)
    out={'common_full':evaluate(aa,bb,reg)}
    print('COVERAGE_PANEL '+label+' common_full '+json.dumps(slim(out['common_full']),allow_nan=False),flush=True)
    exact={x[1:] for x in aa}&{x[1:] for x in bb}
    ea={x for x in aa if x[1:] in exact};eb={x for x in bb if x[1:] in exact}
    # Do not remove exact common cells on the basis of which taxon is detected within them.
    out['exact_shared_cells']=evaluate(ea,eb,reg)
    print('COVERAGE_PANEL '+label+' exact_shared_cells '+json.dumps(slim(out['exact_shared_cells']),allow_nan=False),flush=True)
    for i in range(nseed):
        ca,cb=paired_sample(aa,bb,2026120700+i)
        z=evaluate(ca,cb,reg)
        out['rarefied_'+str(i)]=z
        print('COVERAGE_PANEL '+label+' rarefied_'+str(i)+' '+json.dumps(slim(z),allow_nan=False),flush=True)
    return out
def main():
    ranges,src,dis=m.m.m.source_tables();reg,cm,gm=m.m.regions()
    h.CORE=h.CORE+['occurrenceStatus']
    df,meta=h.load();assert meta['sha256']==HIST_SHA
    status=df.occurrenceStatus.fillna('').astype(str).str.strip().str.lower()
    audit={str(k):int(v) for k,v in status.value_counts().items()}
    print('HIST_STATUS '+json.dumps(audit),flush=True)
    a,qc=h.locate(df,ranges,reg);del df
    full,af=cellrows_old(a,False,False)
    hist,ah=cellrows_old(a,True,False)
    exp,ae=cellrows_old(a,True,True)
    raw,nmeta=m.source();assert nmeta['sha256']==MOD_SHA
    b,bqc=m.points(raw,ranges,reg);del raw
    modern,bmeta=cellrows_new(b)
    out={'source_status_audit':audit,'historical_source':meta,'modern_source':nmeta,'historical_qc':qc,'modern_qc':bqc,
        'source_cohorts':{'historical_all_uncertainty':af,'historical_1km':ah,'historical_explicit_1km':ae,'modern_1km':bmeta},'panels':{}}
    print('COVERAGE_SOURCE '+json.dumps(out['source_cohorts'],allow_nan=False),flush=True)
    # Save checkpoint after each set of contrasts, never write original point records.
    for k,x,n in [('matched_uncertainty',hist,6),('all_historical_uncertainty',full,3),('explicit_historical_presence',exp,0)]:
        if k=='explicit_historical_presence' and x==hist:continue
        if len(x)==0:out['panels'][k]={'status':'STOP_no_explicit_records'};continue
        out['panels'][k]=series(x,modern,reg,k,n)
        (O/'results.json').write_text(json.dumps(out,allow_nan=False,indent=2)+'\n')
    small={**out,'panels':{k:{i:slim(z) if 'historical' in z else z for i,z in q.items()} if 'status' not in q else q for k,q in out['panels'].items()}}
    print('COVERAGE_JSON '+json.dumps(small,allow_nan=False),flush=True)
if __name__=='__main__':main()
