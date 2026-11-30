#!/usr/bin/env python3
"""Eastern Pacific eelgrass reproduction vs local damage: exact same-date support.
Cross-sectional spatial contrast; never an individual-level or causal effect."""
import csv,io,math,datetime as D,collections as C,hashlib,json,sys,zipfile
from pathlib import Path
import numpy as np
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
ARCH='8abceb5ed337d4853287a875b7106329ea4cd96e59c63c4d4cefccb64fc18937'
HASH={'shoot_density.csv':'30ab7cebd25acff9abbc079ff543263a4cb4ffb49035965d9bc9fcf0e1e30f94','disease_metrics.csv':'c5c0907e0a1a873b97b1ea8e2c7974ec321b64544a6ab2ed2cf2a6bc1877e91c','shoot_metrics.csv':'8a87dae38f0b3d182bbe6717d988d3814112fc7f80dad31e6669282a883afaa6'}
EXPECTED=[2260,10650,2775]
def sha(b):return hashlib.sha256(b).hexdigest()
def mean(x):return float(np.mean(x)) if len(x) else None
def group(a,f):
    d=C.defaultdict(list)
    for x in a:d[f(x)].append(x)
    return d
def num(x):
    try:
        v=float(x);return v if math.isfinite(v) else None
    except (ValueError,TypeError):return None
def common(r):
    d=D.date.fromisoformat(r['Sample_Date'])
    assert r['Region'] in ('AK','BC','WA','OR','BB','SD') and r['Tidal_Height'] in ('U','L')
    assert r['Site_Code'].strip() and r['Location'].strip()
    t=int(r['Transect']);assert 1<=t<=6
    return (d.isoformat(),r['Region'],r['Site_Code'],r['Tidal_Height'],t)
def load(path):
    b=Path(path).read_bytes();assert sha(b)==ARCH
    out={}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        for (n,h),count in zip(HASH.items(),EXPECTED):
            a=[k for k in z.namelist() if Path(k).name==n];assert len(a)==1
            raw=z.read(a[0]);assert sha(raw)==h
            rr=list(csv.DictReader(io.StringIO(raw.decode('utf-8-sig'))));assert len(rr)==count
            out[n]=rr
    return out
def parse(raw,kind):
    qc=C.Counter();rr=C.defaultdict(list);bad=C.Counter()
    for r in raw:
        try:k=common(r)
        except (ValueError,AssertionError,TypeError):
            qc['invalid_design']+=1;continue
        unit=r['Meter'] if kind=='density' else r['Sample_Id']
        if not unit.strip() or unit in ('nd','NA'):qc['missing_unit']+=1;continue
        rr[k+(unit,)].append(r)
    a=C.defaultdict(list)
    for k,v in rr.items():
        if len({tuple(sorted(x.items())) for x in v})!=1:qc['conflicting_duplicate_rows']+=len(v);continue
        qc['identical_duplicate_rows']+=len(v)-1;r=v[0]
        lat=num(r['TransectBeginDecimalLatitude']);lon=num(r['TransectBeginDecimalLongitude'])
        d={'location':r['Location'],'lat':lat,'lon':lon}
        if kind=='density':
            area=num(r['Density_Quadrat_Size']);t=num(r['Total_Shoots']);f=num(r['Flowering_Shoots']);cover=num(r['Percent_Seagrass'])
            if area is None or area<=0 or t is None or f is None or not (0<=f<=t and t.is_integer() and f.is_integer()):
                qc['invalid_count_or_area']+=1;continue
            if cover is None or not 0<=cover<=1:qc['invalid_cover']+=1;continue
            d.update(area=area,total=t,flower=f,vegetative=t-f,cover=cover)
        elif kind=='disease':
            p=num(r['Prevalence']);s=num(r['Severity'])
            if p not in (0,1) or s is None or not 0<=s<=1:qc['invalid_prevalence_or_severity']+=1;continue
            qc['presence_severity_discordance']+=int(bool(p)!=bool(s>0))
            d.update(prevalence=p,severity=s)
        else:
            val=r['Grazing_Scars'].strip()
            if val not in ('Y','N'):
                qc['unknown_grazing_scar']+=1;bad[val]+=1;continue
            d.update(grazing=float(val=='Y'))
        a[k[:-1]].append(d)
    z={}
    for k,v in a.items():
        if len({x['location'] for x in v})!=1:qc['conflicting_location_transects']+=1;continue
        minimum={'density':2,'disease':5,'shoot':2}[kind]
        if len(v)<minimum:qc['insufficient_replicates_transects']+=1;continue
        co={(x['lat'],x['lon']) for x in v if x['lat'] is not None and x['lon'] is not None}
        if len(co)>1:qc['conflicting_coordinates_transects']+=1;continue
        d={'key':k,'location':v[0]['location'],'coord':list(next(iter(co))) if co else None,'n':len(v)}
        if kind=='density':
            for f in ('area','total','flower','vegetative'):d[f]=sum(x[f] for x in v)
            d['cover']=mean([x['cover'] for x in v])
        else:
            for f in (('prevalence','severity') if kind=='disease' else ('grazing',)):d[f]=mean([x[f] for x in v])
        z[k]=d
    return z,{'source_rows':len(raw),'valid_individual_records':sum(len(v) for v in a.values()),'transects':len(z),'sites':len({k[1:3] for k in z}),'qc':dict(qc),'unknown_grazing_labels':dict(bad)}
def link(ds):
    d,p,g=ds;out={};qc=C.Counter()
    for k in sorted(set(d)&set(p)&set(g)):
        a,b,c=d[k],p[k],g[k]
        if len({x['location'] for x in (a,b,c)})!=1:qc['location_conflicts']+=1;continue
        co={tuple(x['coord']) for x in (a,b,c) if x['coord'] is not None}
        if len(co)>1:qc['coordinate_conflicts']+=1;continue
        out[k]=a|{'prevalence':b['prevalence'],'severity':b['severity'],'grazing':c['grazing'],'n_leaves':b['n'],'n_grazing':c['n']}
    return out,{'intersection_density_disease':len(set(d)&set(p)),'intersection_density_grazing':len(set(d)&set(g)),'intersection_all_before_coordinate_gate':len(set(d)&set(p)&set(g)),'exact_all':len(out),'sites':len({k[1:3] for k in out}),'qc':dict(qc),'density_transects_unmatched_by_year_key':sum((k[0][:4],*k[1:]) not in {(j[0][:4],*j[1:]) for j in p} for k in d)}
def pairs(tr,matched=False,mintran=2):
    by=C.defaultdict(lambda:C.defaultdict(list))
    for k,r in tr.items():by[k[:3]][k[3]].append(r)
    out=[]
    for (date,region,site),z in sorted(by.items()):
        if len(z['U'])<mintran or len(z['L'])<mintran:continue
        def summ(a):
            area=sum(x['area'] for x in a);f=sum(x['flower'] for x in a);v=sum(x['vegetative'] for x in a)
            return {'transects':len(a),'quadrats':sum(x['n'] for x in a),'flower_count':f,'vegetative_count':v,'area':area,'flower_density':f/area,'vegetative_density':v/area,'fraction':f/(f+v) if f+v else None,'cover':mean([x['cover'] for x in a]),**({k:mean([x[k] for x in a]) for k in ('prevalence','severity','grazing')} if matched else {})}
        u,l=summ(z['U']),summ(z['L'])
        vals=[x['coord'][0] for h in ('U','L') for x in z[h] if x['coord'] is not None]
        a={'date':date,'region':region,'site':region+'|'+site,'latitude':mean(vals),'U':u,'L':l}
        for k in ('flower_density','vegetative_density'):a['dlog_'+k]=math.log1p(u[k])-math.log1p(l[k])
        a['dcover']=u['cover']-l['cover']
        a['dfraction']=u['fraction']-l['fraction'] if u['fraction'] is not None and l['fraction'] is not None else None
        if matched:
            for k in ('prevalence','severity','grazing'):a['d'+k]=u[k]-l[k]
        out.append(a)
    return out
def equal_site(a,k):
    by=group([x for x in a if x[k] is not None],lambda x:x['site'])
    return mean([mean([x[k] for x in r]) for r in by.values()])
def summarize(a):
    def one(v):
        d={'n':len(v),'sites':len({x['site'] for x in v}),'regions':len({x['region'] for x in v})}
        for k in ('dlog_flower_density','dlog_vegetative_density','dfraction','dcover','dprevalence','dseverity','dgrazing'):
            if v and k in v[0]:d[k]=equal_site(v,k)
        if v:
            for k in ('flower_density','vegetative_density','fraction'):
                for h in ('U','L'):
                    r=[dict(site=x['site'],val=x[h][k]) for x in v]
                    d[h+'_'+k]=equal_site(r,'val')
            d['opposing_flowering_vegetative']=sum(x['dlog_flower_density']*x['dlog_vegetative_density']<0 for x in v)
            d['flower_higher_upper']=sum(x['dlog_flower_density']>0 for x in v)
            d['flower_higher_lower']=sum(x['dlog_flower_density']<0 for x in v)
            d['both_flowering_zero']=sum(x['U']['flower_count']==x['L']['flower_count']==0 for x in v)
        return d
    return one(a)|{'by_region':{k:one(v) for k,v in sorted(group(a,lambda x:x['region']).items())}}
def cv(a,alpha=3):
    a=[r for r in a if r['latitude'] is not None]
    regions=sorted({r['region'] for r in a})
    if len(regions)<5 or len({r['site'] for r in a})<15 or len(a)<30:return {'status':'INSUFFICIENT','n':len(a),'regions':len(regions),'sites':len({r['site'] for r in a})}
    def x(r):
        d=D.date.fromisoformat(r['date']);return [r['dlog_vegetative_density'],r['dcover'],r['latitude'],d.timetuple().tm_yday,d.year,r['dprevalence'],r['dgrazing']]
    X=np.array([x(r) for r in a]);y=np.array([r['dlog_flower_density'] for r in a])
    masks={'baseline':[0,1,2,3,4],'disease':[0,1,2,3,4,5],'grazing':[0,1,2,3,4,6],'both':[0,1,2,3,4,5,6]}
    pred={k:np.full(len(a),np.nan) for k in masks};folds={}
    for reg in regions:
        te=np.array([r['region']==reg for r in a]);tr=~te
        if tr.sum()<20:return {'status':'INSUFFICIENT_TRAIN','region':reg}
        c=C.Counter(r['site'] for i,r in enumerate(a) if tr[i]);w=np.array([1/c[r['site']] for i,r in enumerate(a) if tr[i]]);w*=len(w)/w.sum()
        co={}
        for k,inds in masks.items():
            xx=X[:,inds];sc=StandardScaler().fit(xx[tr],sample_weight=w);mod=Ridge(alpha=alpha).fit(sc.transform(xx[tr]),y[tr],sample_weight=w)
            pred[k][te]=mod.predict(sc.transform(xx[te]));co[k]=(mod.coef_/sc.scale_).tolist()
        folds[reg]={'n':int(te.sum()),'coefficients':co}
    err={k:[{'site':r['site'],'e':float((p[i]-y[i])**2)} for i,r in enumerate(a)] for k,p in pred.items()}
    mse={k:equal_site(v,'e') for k,v in err.items()}
    for reg in regions:
        folds[reg]['mse']={k:equal_site([e for e,r in zip(v,a) if r['region']==reg],'e') for k,v in err.items()}
    return {'status':'DESCRIPTIVE_HELD_REGION','n':len(a),'sites':len({r['site'] for r in a}),'regions':len(regions),'alpha':alpha,'mse':mse,'skill_vs_baseline':{k:1-v/mse['baseline'] for k,v in mse.items()} if mse['baseline']>0 else None,'folds':folds}
def main():
    raw=load(sys.argv[1]);kinds=('density','disease','shoot');parsed=[parse(raw[n],k) for n,k in zip(HASH,kinds)]
    ds=[x[0] for x in parsed];qc={k:x[1] for k,x in zip(kinds,parsed)}
    j,link_qc=link(ds);p=pairs(ds[0]);m=pairs(j,True)
    out={'source_archive':ARCH,'source_hashes':HASH,'qc':qc,'link_qc':link_qc,'density_only':summarize(p),'matched_biotic':summarize(m),'held_region_cv':{str(alpha):cv(m,alpha) for alpha in (3,1,10)},'one_transect_sensitivity':{'density':summarize(pairs(ds[0],False,1)),'matched':summarize(pairs(j,True,1))},'pairs':p,'matched_pairs':m,'limits':['2019–2021 midsummer snapshots, not annual flowering timing. Flowering shoot density is standing reproductive structure, not seed production or reproductive success. No individual fitness or allocation rate.','Destructive leaf/shoot and density quadrats share transect/date, not necessarily same plants or quadrats; same-day exact keys and compatible location coordinates only. No nearest date, no imputed missing. Disease is image-based lesion prevalence, not measured infection intensity or reproductive tissue damage. Grazing scars are binary leaf history, not animal identity or abundance.','Upper and lower are observed tidal zones, not randomized treatments. Equal site summaries and same-site-date contrasts; no p-values; held-region conditional prediction is descriptive, same support across models. Differences in sampling calendar, temperature, local demography and source-specific protocol remain.','Only five or six regions if support permits; prediction of flowering contrast from contemporaneous observations does not identify causal direction. No timing overlap with herbivores or pollination/otter effect.']}
    Path(sys.argv[2]).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('PACIFIC_RESULT '+json.dumps({k:v for k,v in out.items() if k not in ('pairs','matched_pairs')},allow_nan=False))
if __name__=='__main__':main()
