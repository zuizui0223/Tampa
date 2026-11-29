#!/usr/bin/env python3
"""Moreton nine-campaign observed composition trajectories on common spatial support.
No fixed quadrat, causal mechanism or landscape-weighted estimate.
"""
import collections as C, csv, concurrent.futures as F, hashlib, io, itertools, json, math, statistics as ST, sys, urllib.request as U
from pathlib import Path
import numpy as np
import zipfile
RAW_PINS={'2004-07':'aa8927662d94d8abf8242a296cf63a4bd836a990963a1a278fc07130aee03f3c','2007-08':'03447628f7766b8646bd355eb8f67027f92c25c33dbfdb1a2526e9e7fdcf2109','2012-02':'5c5f6534df0e4d95f4e0a082668da904a296751ed4576d54109ae989f7e24f4a','2013-02':'0fea797b6bd16db62bb0618d7a0d1e9ec06be21e2bc6995f58f4b827edb5f7c9','2013-05':'ca78f636319175b2c1d3a41f2b40f03d2ce927565fd14f2fc32cb597024c4586','2014-07':'0b167ab20a21d94f8fed44213fba7094858ca590f3e6c1adef162c412432cedd','2015-06':'dcfe04a53c298b4dae17d2c7648dcf741817d4e00916d0a1afc6d67eef690a10'}
def archived_bytes(label):
    expected=(PIN|RAW_PINS)[label]
    for path in ('prior_long.zip','prior_provider.zip'):
        with zipfile.ZipFile(path) as z:
            for info in z.infolist():
                if info.is_dir():continue
                b=z.read(info)
                if hashlib.sha256(b).hexdigest()==expected:return b
    raise ValueError('No pinned archived bytes for '+label)
SPECS={'2004-07':'846264','2007-08':'846142','2011-06':'846143','2012-02':'846144','2012-06':'846146','2013-02':'846185','2013-05':'846186','2014-07':'846266','2015-06':'867188'}
PIN={'2011-06':'ecd000b5b44f126a429e3e678a9e2987aa6c7e4c356903e45bb803ccb65f0cd3','2012-06':'5c894f0a0235c863e23e318cd530d617dfadad39ba619a83541c95a1987be756'}
NAMES=['Cymodocea serrulata','Halodule uninervis','Halophila ovalis','Halophila spinulosa','Syringodium isoetifolium','Zostera muelleri']
FIELDS=['C. serrulata cov','H. uninervis cov','H. ovalis cov','H. spinulosa cov','S. isoetifolium cov','Z. muelleri cov']
PLUS=[['C. serrulata + algae cov'],['H. uninervis + algae cov'],['H. ovalis + algae cov'],['H. spinulosa + algae cov'],['S. isoetifolium + epiphyte cov','S. isoetifolium + hairy algae cov'],['Z. muelleri + algae cov','Z. muelleri + dark cov']]
def q(v):
    return list(map(float,np.quantile(v,[.25,.5,.75]))) if len(v) else None
def get(item):
    label,doi=item;url='https://doi.pangaea.de/10.1594/PANGAEA.'+doi+'?format=textfile';r={'doi':doi,'url':url}
    try:
        b=archived_bytes(label)
        assert len(b)<30_000_001
        sha=hashlib.sha256(b).hexdigest();r['sha256']=sha
        if label in PIN:assert sha==PIN[label], 'prior bytes drift'
        Path('moreton_long').mkdir(exist_ok=True);Path('moreton_long',label+'.tsv').write_bytes(b)
        s=b.decode('utf-8-sig');assert '*/' in s
        tab=list(csv.reader(io.StringIO(s.split('*/',1)[1].strip('\r\n')),delimiter='\t'));h=tab[0];rr=[x for x in tab[1:] if x]
        r.update(provider_rows=len(rr),header=h)
        assert all(len(x)==len(h) for x in rr)
        def col(p):
            a=[i for i,x in enumerate(h) if x.strip().lower().startswith(p.lower())]
            assert len(a)==1,(p,a)
            return a[0]
        base=['Date/Time','Latitude','Longitude','UTM east','UTM north','UTM Zone','URL image','Seagr cov']+FIELDS
        extra=['Seagr in epiphyte cov','Seagr detritus cov','Seagr indet cov']+sum(PLUS,[])
        omitted=set(extra if label=='2004-07' else ['C. serrulata + algae cov','H. uninervis + algae cov'] if label=='2007-08' else [])
        ids={p:col(p) for p in base+[k for k in extra if k not in omitted]}
        assert all(not any(x.strip().lower().startswith(p.lower()) for x in h) for p in omitted)
        r['not_separately_coded']=sorted(omitted)
        qc=C.Counter();groups=C.defaultdict(list);dates=C.Counter();zones=C.Counter()
        for x in rr:
            dates[x[ids['Date/Time']][:10]]+=1;zones[x[ids['UTM Zone']]]+=1
            date=x[ids['Date/Time']][:10]
            if not (('2004-07-28'<=date<='2004-08-03') if label=='2004-07' else date.startswith(label)):qc['outside_campaign']+=1;continue
            u=x[ids['URL image']].strip()
            if not u:qc['missing_photo_url']+=1;continue
            groups[u].append(x)
        a=[];closure=[]
        for u,vs in sorted(groups.items()):
            if len({tuple(x) for x in vs})!=1:qc['conflicting_photo_rows']+=len(vs);continue
            qc['identical_duplicates']+=len(vs)-1;x=vs[0]
            try:
                e,n,lat,lon=[float(x[ids[p]]) for p in ['UTM east','UTM north','Latitude','Longitude']]
                assert 500000<=e<=600000 and 6900000<=n<=7100000 and -27.6<=lat<=-27.2 and 153.2<=lon<=153.6
                assert x[ids['UTM Zone']]=='56J'
            except (ValueError,AssertionError):qc['coordinate_or_zone']+=1;continue
            try:
                vals={p:float(x[ids[p]]) for p in ['Seagr cov']+FIELDS+[k for k in extra if k not in omitted]}
                # Not separately coded: do not impute a missing measured species. Only add categories actually available.
                vals.update({p:0. for p in omitted})
                assert all(math.isfinite(v) and 0<=v<=100 for v in vals.values())
            except (ValueError,AssertionError):qc['cover_missing_or_invalid']+=1;continue
            sp=np.array([vals[p]+sum(vals[k] for k in plus) for p,plus in zip(FIELDS,PLUS)])
            total=vals['Seagr cov']+vals['Seagr in epiphyte cov']
            if total>100.001 or sp.sum()>100.001:qc['invalid_total']+=1;continue
            closure.append([total-sp.sum(),total-sp.sum()-vals['Seagr indet cov']-vals['Seagr detritus cov']])
            a.append((e,n,np.r_[total,sp]))
        assert len(a)+sum(qc.values())==len(rr)
        r.update(state='ACQUIRED',valid=len(a),qc=dict(qc),dates=dict(dates),zones=dict(zones),closure_q=[q(x) for x in np.array(closure).T] if closure else None)
        return label,a,r
    except Exception as e:
        r.update(state='STOP',reason=repr(e));return label,[],r
def maps(a,w,shift,fine):
    # If fine is used, equal-weight common subcells, not photos. All maps use same origin.
    d=C.defaultdict(lambda:C.defaultdict(list))
    for x,y,v in a:
        k=(math.floor((x+shift)/w),math.floor((y+shift)/w))
        j=(math.floor((x+shift)/fine),math.floor((y+shift)/fine)) if fine else (0,0)
        d[k][j].append(v)
    return d
def common(maps,minimum,fine):
    for k in sorted(set.intersection(*(set(x) for x in maps))):
        ds=[x[k] for x in maps]
        js=sorted(set.intersection(*(set(x) for x in ds)))
        if fine:
            js=[j for j in js if min(len(x[j]) for x in ds)>=2]
            if len(js)<2:continue
        if not js or min(sum(len(x[j]) for j in js) for x in ds)<minimum:continue
        v=[np.mean([np.mean(x[j],axis=0) for j in js],axis=0) if fine else np.mean(x[js[0]],axis=0) for x in ds]
        yield k,np.array(v),[sum(len(x[j]) for j in js) for x in ds],len(js)
def bc(a,b):
    if a.sum()<=0 or b.sum()<=0:return None
    return float(.5*abs(a/a.sum()-b/b.sum()).sum())
def paired(ms,minimum,fine):
    rr=list(common(ms,minimum,fine));rows=[]
    for k,v,n,js in rr:
        z=bc(v[0,1:],v[1,1:])
        rows.append((k,v,n,js,z))
    stable=[r[4] for r in rows if r[4] is not None and abs(r[1][0,0]-r[1][1,0])<=10]
    named=[r[4] for r in rows if r[4] is not None and abs(r[1][0,1:].sum()-r[1][1,1:].sum())<=10]
    return {'cells':len(rows),'photos':[sum(r[2][i] for r in rows) for i in range(2)],'median_abs_cover_change':q([abs(r[1][0,0]-r[1][1,0]) for r in rows]),'both_positive':sum(r[4] is not None for r in rows),'composition_q':q([r[4] for r in rows if r[4] is not None]),'stable_n':len(stable),'stable_ge025':sum(v>=.25 for v in stable),'stable_ge05':sum(v>=.5 for v in stable),'stable_composition_q':q(stable),'stable_named_n':len(named),'stable_named_ge025':sum(v>=.25 for v in named),'stable_named_q':q(named)}
def trajectory(ms,minimum,fine,labels):
    rows=[];allrows=list(common(ms,minimum,fine))
    for k,v,n,js in allrows:
        if np.any(v[:,1:].sum(axis=1)<=0):continue
        comp=v[:,1:]/v[:,1:].sum(axis=1)[:,None]
        steps=.5*abs(np.diff(comp,axis=0)).sum(axis=1);path=steps.sum();end=.5*abs(comp[-1]-comp[0]).sum()
        start_end=abs(v[-1,0]-v[0,0]);span=float(np.ptp(v[:,0]))
        base=.5*abs(comp-comp[0]).sum(axis=1)
        rows.append({'cell':k,'n':n,'subcells':js,'cover':v[:,0].tolist(),'named_cover':v[:,1:].sum(axis=1).tolist(),'composition':comp.tolist(),'steps':steps.tolist(),'path':float(path),'end':float(end),'directionality':float(end/path) if path>1e-12 else None,'cover_span':span,'endpoint_cover_change':float(start_end),'base_distance':base.tolist(),'dominant_changed':int(comp[0].argmax()!=comp[-1].argmax()),'dominant_switches':int((np.diff(comp.argmax(axis=1))!=0).sum())})
    # Distinguish endpoint-stable from stable at every observed visit.
    def summarize(a):
        return {'n':len(a),'end_q':q([x['end'] for x in a]),'path_q':q([x['path'] for x in a]),'directionality_q':q([x['directionality'] for x in a if x['directionality'] is not None]),'cover_span_q':q([x['cover_span'] for x in a]),'end_ge025':sum(x['end']>=.25 for x in a),'end_ge05':sum(x['end']>=.5 for x in a),'ever_ge025':sum(max(x['base_distance'])>=.25 for x in a),'return_ge025_to_lt025':sum(max(x['base_distance'])>=.25 and x['end']<.25 for x in a),'dominant_changed':sum(x['dominant_changed'] for x in a),'dominant_switches_q':q([x['dominant_switches'] for x in a]),'base_distance_medians':[float(np.median([x['base_distance'][i] for x in a])) for i in range(len(labels))] if a else None}
    return {'labels':labels,'common_cells':len(allrows),'photos':[sum(r[2][i] for r in allrows) for i in range(len(labels))],'all':summarize(rows),'end_stable':summarize([x for x in rows if x['endpoint_cover_change']<=10]),'span_stable':summarize([x for x in rows if x['cover_span']<=10]),'rows':rows}
def selftest():
    a=np.array([50,30,20,0,0,0,0]);b=np.array([50,0,50,0,0,0,0]);c=np.array([50,30,20,0,0,0,0])
    assert bc(a[1:],b[1:])==.6
    ms=[maps([(10,10,x)]*3,200,0,None) for x in (a,b,c)]
    r=trajectory(ms,3,None,['a','b','c']);assert r['span_stable']['return_ge025_to_lt025']==1 and r['all']['end_ge025']==0
def main():
    selftest();out=Path('moreton_long');out.mkdir(exist_ok=True)
    with F.ThreadPoolExecutor(max_workers=5) as ex:got=list(ex.map(get,SPECS.items()))
    data={k:a for k,a,r in got if r['state']=='ACQUIRED' and len(a)>=100};audit={k:r for k,a,r in got}
    panels={'all_winter_2004_2015':['2004-07','2007-08','2011-06','2012-06','2013-05','2014-07','2015-06'],'winter_2011_2014':['2011-06','2012-06','2013-05','2014-07'],'winter_2011_2015':['2011-06','2012-06','2013-05','2014-07','2015-06'],'all_2011_2015':['2011-06','2012-02','2012-06','2013-02','2013-05','2014-07','2015-06']}
    result={'source':audit,'species':NAMES,'pairwise':{},'trajectory':{},'limits':['Observed sampled grid/subcell averages, not fixed plots or individual survival. Sampling design and observer differences (2004/2007 vs later), month differences and patchiness can alter observed cover.','Early survey aggregate and species codes are not fully harmonized; no separately coded epiphyte categories were added where absent. The 2004/2007 series is descriptive only. No pooling across grids or years; same grid cell common support is not spatial independence. Fine support uses shared subcells and equal subcell weights, not exact photos. Thresholds chosen after previous two-year analysis; descriptive, no p-value.','All campaigns attempted; no silent dropping of missing campaign from named panel. 2015 is additional source not in original paper.']}
    for w,shift,fine in [(200,0,None),(200,100,None),(100,0,None),(500,0,None),(200,0,50),(200,0,25),(500,0,50)]:
        key=str((w,shift,fine));gm={k:maps(a,w,shift,fine) for k,a in data.items()}
        result['pairwise'][key]={a+'__'+b:paired([gm[a],gm[b]],3,fine) for a,b in itertools.combinations(gm,2)}
        result['trajectory'][key]={n:trajectory([gm[k] for k in labels],3,fine,labels) if all(k in gm for k in labels) else {'STOP':'missing campaign','missing':[k for k in labels if k not in gm]} for n,labels in panels.items()}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    compact={'source':{k:{j:x for j,x in v.items() if j!='header'} for k,v in audit.items()},'trajectory':{k:{n:{j:x for j,x in v.items() if j!='rows'} for n,v in a.items()} for k,a in result['trajectory'].items()},'pairwise_primary':result['pairwise']['(200, 0, None)'],'pairwise_fine50':result['pairwise']['(200, 0, 50)'],'limits':result['limits']}
    print('LONG_JSON '+json.dumps(compact,allow_nan=False))
if __name__=='__main__':main()
