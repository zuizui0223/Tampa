#!/usr/bin/env python3
"""Disease-only larger support and leaf-size control; source duplicate-key audit."""
import collections as C,datetime as D,importlib.util,json,math,sys
from pathlib import Path
import numpy as np
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
p=Path(__file__).with_name('253_pacific_flowering_exposure.py')
s=importlib.util.spec_from_file_location('m253',p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
def audit(raw):
    d=C.defaultdict(list);invalid=C.Counter()
    for r in raw:
        try:k=m.common(r)
        except (ValueError,AssertionError,TypeError):
            invalid[(r['Region'],r['Transect'],r['Tidal_Height'])]+=1;continue
        d[k+(r['Meter'],)].append(r)
    conf=[(k,v) for k,v in d.items() if len({tuple(sorted(r.items())) for r in v})>1]
    diff=C.Counter();region=C.Counter();same_counts=0;examples=[]
    for k,v in conf:
        region[k[1]]+=len(v);fields=[f for f in v[0] if len({r[f] for r in v})>1];diff.update(fields)
        same_counts+=len({tuple(r[f] for f in ('Density_Quadrat_Size','Total_Shoots','Flowering_Shoots','Percent_Seagrass')) for r in v})==1
        if len(examples)<6:examples.append({'key':k,'n':len(v),'varying_fields':fields,'samples':[{'id':r['Sample_Id'],'location':r['Location'],'total':r['Total_Shoots'],'flower':r['Flowering_Shoots'],'notes':r['Notes'],'coord':[r['TransectBeginDecimalLatitude'],r['TransectBeginDecimalLongitude']]} for r in v[:3]]})
    return {'conflict_groups':len(conf),'conflicting_rows_by_region':dict(region),'differing_fields_group_counts':dict(diff),'groups_with_identical_core_density_fields':same_counts,'invalid_design':{str(k):v for k,v in invalid.items()},'examples':examples}
def morph(raw):
    d=C.defaultdict(list);qc=C.Counter()
    for r in raw:
        try:k=m.common(r)
        except (ValueError,AssertionError,TypeError):qc['invalid_design']+=1;continue
        if not r['Sample_Id'].strip() or r['Sample_Id'] in ('nd','NA'):qc['missing_unit']+=1;continue
        d[k+(r['Sample_Id'],)].append(r)
    z=C.defaultdict(list)
    for k,v in d.items():
        if len({tuple(sorted(x.items())) for x in v})!=1:qc['conflicting_rows']+=len(v);continue
        r=v[0];a=m.num(r['Longest_Blade_Length']);b=m.num(r['Sheath_Length'])
        if a is None or a<=0 or b is None or b<0:qc['missing_size']+=1;continue
        lat=m.num(r['TransectBeginDecimalLatitude']);lon=m.num(r['TransectBeginDecimalLongitude'])
        z[k[:-1]].append({'leaf':a,'sheath':b,'location':r['Location'],'coord':(lat,lon) if lat is not None and lon is not None else None})
    out={}
    for k,v in z.items():
        if len(v)<2:continue
        loc={x['location'] for x in v};co={x['coord'] for x in v if x['coord'] is not None}
        if len(loc)!=1 or len(co)>1:qc['conflicting_transect']+=1;continue
        out[k]={'leaf':m.mean([x['leaf'] for x in v]),'sheath':m.mean([x['sheath'] for x in v]),'location':next(iter(loc)),'coord':list(next(iter(co))) if co else None,'n_size':len(v)}
    return out,dict(qc)
def link(d,p,g=None):
    out={};q=C.Counter()
    support=set(d)&set(p) if g is None else set(d)&set(p)&set(g)
    for k in sorted(support):
        rs=[d[k],p[k]]+([g[k]] if g is not None else [])
        if len({x['location'] for x in rs})!=1:q['location_conflict']+=1;continue
        if len({tuple(x['coord']) for x in rs if x['coord'] is not None})>1:q['coordinate_conflict']+=1;continue
        out[k]=d[k]|{x:p[k][x] for x in ('prevalence','severity')}
        if g is not None:out[k].update({x:g[k][x] for x in ('leaf','sheath')})
    return out,dict(q)
def pair(tr):
    a=m.pairs(tr)
    by=m.group(list(tr.values()),lambda x:tuple(x['key'][:3]))
    for r in a:
        key=(r['date'],r['region'],r['site'].split('|')[1]);v=by[key]
        for f in ('prevalence','severity','leaf','sheath'):
            if f not in v[0]:continue
            for h in ('U','L'):r[h][f]=m.mean([x[f] for x in v if x['key'][3]==h])
            r['d'+f]=r['U'][f]-r['L'][f]
        if 'leaf' in v[0]:
            for f in ('leaf','sheath'):r['dlog_'+f]=math.log1p(r['U'][f])-math.log1p(r['L'][f])
    return a
def cv(a,alpha):
    a=[r for r in a if r['latitude'] is not None];regions=sorted({r['region'] for r in a})
    if len(a)<30 or len(regions)<5 or len({r['site'] for r in a})<15:return {'status':'INSUFFICIENT','n':len(a),'sites':len({r['site'] for r in a}),'regions':len(regions)}
    size='dlog_leaf' in a[0]
    fs=['dlog_vegetative_density','dcover','latitude','doy','year'];extra=['dlog_leaf','dlog_sheath'] if size else []
    for r in a:
        d=D.date.fromisoformat(r['date']);r['doy']=d.timetuple().tm_yday;r['year']=d.year
    specs={'base':fs,'prevalence':fs+['dprevalence'],'severity':fs+['dseverity']}
    if size:specs|={'size_base':fs+extra,'size_prevalence':fs+extra+['dprevalence'],'size_severity':fs+extra+['dseverity']}
    y=np.array([r['dlog_flower_density'] for r in a]);pr={k:np.full(len(a),np.nan) for k in specs};folds={}
    for reg in regions:
        te=np.array([r['region']==reg for r in a]);tr=~te
        if tr.sum()<20:return {'status':'INSUFFICIENT_TRAIN','region':reg}
        c=C.Counter(r['site'] for i,r in enumerate(a) if tr[i]);w=np.array([1/c[r['site']] for i,r in enumerate(a) if tr[i]]);w*=len(w)/w.sum()
        folds[reg]={'n':int(te.sum()),'disease_coefficients':{},'mse':{}}
        for k,f in specs.items():
            X=np.array([[r[v] for v in f] for r in a]);sc=StandardScaler().fit(X[tr],sample_weight=w);fit=Ridge(alpha=alpha).fit(sc.transform(X[tr]),y[tr],sample_weight=w)
            pr[k][te]=fit.predict(sc.transform(X[te]))
            if k.endswith(('prevalence','severity')):folds[reg]['disease_coefficients'][k]=float(fit.coef_[-1]/sc.scale_[-1])
    mse={}
    for k,p in pr.items():
        e=[{'site':r['site'],'region':r['region'],'v':float((p[i]-y[i])**2)} for i,r in enumerate(a)]
        mse[k]=m.equal_site(e,'v')
        for reg in regions:folds[reg]['mse'][k]=m.equal_site([x for x in e if x['region']==reg],'v')
    return {'status':'DESCRIPTIVE_HELD_REGION','n':len(a),'sites':len({r['site'] for r in a}),'regions':len(regions),'mse':mse,'skill':{k:1-v/mse['size_base' if k.startswith('size_') else 'base'] for k,v in mse.items()},'folds':folds}
def main():
    raw=m.load(sys.argv[1]);d,dq=m.parse(raw['shoot_density.csv'],'density');p,pq=m.parse(raw['disease_metrics.csv'],'disease');g,gq=morph(raw['shoot_metrics.csv'])
    panels={};ledger={}
    for label,ma in [('disease_only',None),('disease_size',g)]:
        j,q=link(d,p,ma);a=pair(j);ledger[label]=a
        panels[label]={'transects':len(j),'sites':len({k[1:3] for k in j}),'join_qc':q,'summary':m.summarize(a),'cv':{str(x):cv(a,x) for x in (3,1,10)}}
    out={'source_archive':m.ARCH,'density_duplicate_audit':audit(raw['shoot_density.csv']),'morphology_qc':gq,'panels':panels,'pairs':ledger,'limits':['Follow-up after opening first result, not prospective confirmation or independent study. All previous density quality gates unchanged. Disagreement audit does not repair source records.','Disease-only support avoids selection on grazing scar availability; size panel uses source longest blade and sheath lengths, not measured plant age or phenological stage. Added proxies may be mediators or confounders; no adjustment identifies causal disease effect.','Within-site-date upper-minus-lower log1p flowering density contrasts. Separate prevalence and severity (not equivalent), baseline includes vegetative density and cover differences, latitude, day, year. Held-region CV with identical support per panel, 5 geographic regions at most. No p-value or causal stress-induced reproduction claim.']}
    Path(sys.argv[2]).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('DISEASE_CHECK '+json.dumps({k:v for k,v in out.items() if k!='pairs'},allow_nan=False))
if __name__=='__main__':main()
