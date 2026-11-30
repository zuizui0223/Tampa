#!/usr/bin/env python3
"""Inoculation contrasts for vegetative stocks, not sexual reproduction."""
import collections as C,csv,hashlib,io,json,math,sys,zipfile
from pathlib import Path
import numpy as np
ARCH='1094111230fabe705c517394d79252ec69dd249b0a854a44e4316ad184ce784c'
H={'897184':'b9d2f11ff3b86a2d20c411950f247f26b07ff99c90e674c6f9785859c4cdc249','869862':'2a6e8301387cd932f0918228720c35e917bcb4a7410cdf1cc6c525bfd5ebc1a8','869863':'3fd92cb58ee213743ef239f02f447c35a1677ecec286ecf975af6cbc10d3de2f'}
def load(path):
    b=Path(path).read_bytes();assert hashlib.sha256(b).hexdigest()==ARCH
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        out={}
        for id,h in H.items():
            k=[x for x in z.namelist() if Path(x).name==id+'.tsv'];assert len(k)==1
            raw=z.read(k[0]);assert hashlib.sha256(raw).hexdigest()==h
            rr=list(csv.reader(io.StringIO(raw.decode('utf-8-sig').split('*/',1)[1].strip('\r\n')),delimiter='\t'));assert all(len(x)==len(rr[0]) for x in rr)
            out[id]=rr
    return out
def mean(v):return float(np.mean(v)) if len(v) else None
def num(v,integer=False):
    try:x=float(v);return x if math.isfinite(x) and x>=0 and (not integer or x.is_integer()) else None
    except ValueError:return None
def group(a,f):
    d=C.defaultdict(list)
    for x in a:d[f(x)].append(x)
    return d
def result(rows,fields,seed=20261130):
    # Pair within tank and light when possible, average light-specific contrasts within tank.
    d=group(rows,lambda r:r['tank']);rng=np.random.default_rng(seed)
    out={}
    for f in fields:
        v=[(k,mean([r['delta'][f] for r in a if r['delta'][f] is not None])) for k,a in sorted(d.items())]
        v=[(k,x) for k,x in v if x is not None]
        a=np.array([x for _,x in v]);n=len(a)
        ci=np.quantile(a[rng.integers(n,size=(20000,n))].mean(1),[.025,.975]).tolist() if n>=5 else None
        out[f]={'tanks':n,'mean_delta':mean(a),'conditional_tank_bootstrap95':ci,'positive':int((a>0).sum()),'negative':int((a<0).sum()),'zero':int((a==0).sum()),'tank_deltas':dict(v)}
    return out
def paired(a,key,fields):
    rows=[]
    for k,v in sorted(group(a,key).items()):
        g=group(v,lambda r:r['inoc']);assert set(g)=={'yes','no'},(k,len(v))
        z={};counts={};diff={}
        for f in fields:
            z[f]={s:mean([r[f] for r in g[s] if r[f] is not None]) for s in ('yes','no')}
            counts[f]={s:sum(r[f] is not None for r in g[s]) for s in ('yes','no')}
            diff[f]=z[f]['yes']-z[f]['no'] if all(counts[f][s]>=2 for s in ('yes','no')) else None
        rows.append({'tank':k[0],'stratum':list(k),'means':z,'n':counts,'delta':diff})
    return rows
def exp2013(r,w):
    assert len(r)==73 and r[0]==['Date/Time','Species','ID','T:nutrients','Treat','Meso label','Dry m [g]','Shoots [#]','Leaf prod [#]','Leaf growth rate [cm/day]']
    assert len(w)==721 and len({x[2] for x in r[1:]})==72
    a=[];qc=C.Counter()
    for x in r[1:]:
        assert x[1]=='Zostera marina' and x[3] in ('6','57') and x[4] in ('yes','no')
        a.append({'id':x[2],'nutrient':x[3],'inoc':x[4],'tank':x[5],'mass':num(x[6]),'shoots':num(x[7],True),'new_leaves':num(x[8],True),'growth':num(x[9])})
    assert len(group(a,lambda x:x['tank']))==6
    # Check design from original treatment records rather than assume nesting.
    design={k:{'n':len(v),'nutrient':sorted({x['nutrient'] for x in v}),'inoc_counts':dict(C.Counter(x['inoc'] for x in v))} for k,v in group(a,lambda x:x['tank']).items()}
    assert all(len(v['nutrient'])==1 and v['inoc_counts']=={'yes':6,'no':6} for v in design.values())
    fs=['mass','shoots','new_leaves','growth'];rows=paired(a,lambda r:(r['tank'],r['nutrient']),fs)
    # Tissue-specific disease observations in distinct dates, not a survival series. Audit missingness.
    ww=group(w[1:],lambda x:(x[2],x[6]));assert all(len(v)==1 for v in ww.values()) and len(ww)==720
    ref={r['id']:r for r in a}
    for x in w[1:]:
        assert x[2] in ref and (x[3],x[4],x[5])==(ref[x[2]]['nutrient'],ref[x[2]]['inoc'],ref[x[2]]['tank'])
    lesions={}
    for day in ('1','3','7','20'):
        lesions[day]={}
        for k,i in [('leaf2',7),('leaf3',8)]:
            lesions[day][k]={}
            for s in ('yes','no'):
                v=[num(x[i]) for x in w[1:] if x[6]==day and x[4]==s];lesions[day][k][s]={'observed':sum(x is not None for x in v),'mean_observed':mean([x for x in v if x is not None])}
    return {'plants':len(a),'design':design,'paired':result(rows,fs),'nutrient_specific':{n:result([x for x in rows if x['stratum'][1]==n],fs) for n in ('6','57')},'rows':rows,'lesions':lesions,'missing_outcomes':{f:sum(x[f] is None for x in a) for f in fs}}
def exp2015(r):
    assert len(r)==433 and len(r[0])==23 and r[0][22].startswith('Shoots')
    a=[];qc=C.Counter();seen=set()
    for x in r[1:]:
        if x[1]!='end':continue
        assert x[2]=='24' and x[3]=='Zostera marina' and x[7] in ('no_heatwave','heat_wave') and x[8] in ('12','25') and x[9] in ('40','195') and x[10] in ('yes','no')
        assert x[4] not in seen;seen.add(x[4])
        # Tank ID includes A/B side in source. Verify numeric stem against 12 tanks and crossed treatment.
        tank=x[6].rstrip('AB');assert tank.isdigit()
        a.append({'sample':x[4],'pot':x[5],'tank_label':x[6],'tank':tank,'heat':x[7],'sal':x[8],'light':x[9],'inoc':x[10],'shoots':num(x[22],True),'ag':num(x[17]),'bg':num(x[18]),'rhizome_starch':num(x[20]),'leaf_starch':num(x[19]),'sucrose':num(x[21])})
    assert len(a)==144 and len(group(a,lambda x:x['tank']))==12
    design={}
    for k,v in group(a,lambda x:x['tank']).items():
        assert len({(x['heat'],x['sal']) for x in v})==1
        zz=group(v,lambda x:(x['light'],x['inoc']));assert len(zz)==4 and all(len(s)==3 and len({x['pot'] for x in s})==1 for s in zz.values())
        design[k]={'heat':v[0]['heat'],'sal':v[0]['sal'],'n':len(v),'pot_count':len({x['pot'] for x in v}),'tank_labels':sorted({x['tank_label'] for x in v})}
    fs=['shoots','ag','bg','rhizome_starch','leaf_starch','sucrose'];rows=paired(a,lambda r:(r['tank'],r['heat'],r['sal'],r['light']),fs)
    # Compare final endpoints. Initial shoots not supplied, cannot compute new-shoot production.
    # No imputation; one ambiguous ?4 and negative starch strings excluded.
    # Per-tank mean across light conditions; separate treatment summaries descriptive only.
    by={str(k):result([x for x in rows if tuple(x['stratum'][1:])==k],fs) for k in sorted({tuple(x['stratum'][1:]) for x in rows})}
    return {'end_rows':len(a),'design':design,'paired':result(rows,fs),'by_environment':by,'rows':rows,'missing_outcomes':{f:sum(x[f] is None for x in a) for f in fs}}
def main():
    r=load(sys.argv[1]);a=exp2013(r['869862'],r['869863']);b=exp2015(r['897184'])
    v={'source_archive':ARCH,'source_sha256':H,'2013':a,'2015':b,'limits':['Two separate experiments on eelgrass, nutrient treatments (2013) and temperature/salinity/light (2015), not independent sites or a meta-analysis. Inoculation and controls within same tank; waterborne spillover possible. Contrasts are observed group endpoints, not a claim of randomized allocation of individual shoots or verified infection-free controls.','Final shoot counts are vegetative standing stocks (initial plants already may have side shoots), not new clonal output unless baseline recorded. Neither dataset measures flowering, fruit or seed production. No tradeoff estimate or mediation.','Equal paired tank means; in 2015 first pair within light then average available light contrasts. Missing values not zero, require >=2 recorded plants per condition. Conditional tank bootstrap within observed tanks descriptive (6/12 tanks); not multiple-outcome adjusted tests. Negative concentrations and ?4 are excluded rather than silently corrected.','Original papers already report growth effects under nutrient limitation and limited multivariate inoculation response under environmental stress. This reanalysis separates final shoot stock from other endpoints, not a discovery of infection effects.']}
    Path(sys.argv[2]).write_text(json.dumps(v,indent=2,allow_nan=False)+'\n')
    print('INFECTION_RESULT '+json.dumps({**v,'2013':{k:x for k,x in a.items() if k!='rows'},'2015':{k:x for k,x in b.items() if k not in ('rows','by_environment')}},allow_nan=False))
if __name__=='__main__':main()
