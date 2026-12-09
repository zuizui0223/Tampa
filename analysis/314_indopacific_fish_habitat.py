#!/usr/bin/env python3
"""Paired Indo-Pacific seagrass and BRUV data; occupancy-conditional fish observation indices."""
import collections as C,csv,hashlib,io,json,math,re,urllib.request as U
from pathlib import Path
import numpy as np
O=Path('indopacific_fish_habitat');O.mkdir(exist_ok=True)
DOIS={'plant':'10.1594/PANGAEA.965568','fish':'10.1594/PANGAEA.965593'}
def get(doi):
    errors=[]
    for url in ('https://doi.org/'+doi,'https://doi.pangaea.de/'+doi+'?format=textfile'):
        try:
            req=U.Request(url,headers={'Accept':'text/tab-separated-values','Accept-Encoding':'identity','User-Agent':'Seagrass research data audit/1.0'})
            with U.urlopen(req,timeout=90) as f:b=f.read(20_000_001)
            assert len(b)<=20_000_000
            lines=b.decode('utf-8-sig').splitlines()
            ix=[i for i,s in enumerate(lines) if s.startswith('Event\t')]
            assert len(ix)==1,('header unresolved',len(ix))
            rows=list(csv.reader(io.StringIO('\n'.join(lines[ix[0]:])),delimiter='\t'))
            h=rows[0];a=[r for r in rows[1:] if any(x.strip() for x in r)]
            assert all(len(r)==len(h) for r in a),(len(h),C.Counter(map(len,a)))
            return h,a,{'doi':doi,'url':url,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'rows':len(a),'header':h,'previous_errors':errors}
        except Exception as e:errors.append({'url':url,'error':repr(e)})
    raise RuntimeError(errors)
def num(s):
    try:
        x=float(s)
        return x if math.isfinite(x) else None
    except (TypeError,ValueError):return None
def normalized(s):return ' '.join(s.strip().lower().split())
def pref(h,checks):
    for i,p in checks.items():assert h[i].lower().startswith(p.lower()),(i,p,h[i])
def key(r,kind):
    if kind=='plant':
        event,lat,lon,dt,season,code,_,country,area,site=r[:10]
    else:
        event,lat,lon,_,_,dt,country,_,area,site,code,_,season=r[:13]
    lat,lon=num(lat),num(lon)
    if not all(x.strip() for x in (event,dt,season,code,country,area,site)) or lat is None or lon is None:return None
    if not re.fullmatch(r'\d{4}-\d{2}-\d{2}(?:T.*)?',dt.strip()):return None
    try:
        import datetime as D
        day=D.date.fromisoformat(dt[:10]).isoformat()
    except ValueError:return None
    return (event.strip(),code.strip(),day,country.strip(),area.strip(),site.strip(),normalized(season)),lat,lon
def join(ph,pa,fh,fa):
    # Published PANGAEA parameter order (1-based) validated against original headers.
    assert len(ph)==28 and len(fh)==379,(len(ph),len(fh))
    pref(ph,{0:'Event',1:'Latitude',2:'Longitude',3:'Date/Time',4:'Season',5:'ID',6:'Quadrat',7:'Country',8:'Area',9:'Site',10:'Seagr cov',11:'Algae cov',12:'Epiphytes cov',13:'C. rotundata',14:'H. ovalis',15:'T. hemprichii',16:'H. uninervis',17:'S. isoetifolium',18:'E. acoroides',19:'O. serrulata',20:'H. pinifolia',21:'T. ciliatum',22:'Canopy h',23:'Canopy h',24:'Canopy h',25:'Canopy h',26:'S level',27:'Sediment'})
    pref(fh,{0:'Event',1:'Latitude',2:'Longitude',3:'Plot of land',4:'Site',5:'Date/Time',6:'Country',7:'ID',8:'Area',9:'Site',10:'ID',11:'Data source',12:'Season',13:'Comment',14:'Fishing inten',15:'Comment',16:'Type',17:'Depth water',18:'Visib',19:'Wind force',20:'Wind dir',21:'State sea',22:'Cloud cov',23:'C. inermis',378:'A. hispidus'})
    assert all('[#]' in h for h in fh[23:]),[h for h in fh[23:] if '[#]' not in h][:10]
    audit=C.Counter();p=C.defaultdict(list);f=C.defaultdict(list)
    for r in pa:
        z=key(r,'plant')
        if z is None:audit['plant_invalid_key']+=1;continue
        p[z[0]].append((r,z[1:]))
    for r in fa:
        z=key(r,'fish')
        if z is None:audit['fish_invalid_key']+=1;continue
        f[z[0]].append((r,z[1:]))
    audit.update(plant_keys=len(p),fish_keys=len(f),exact_key_intersection=len(p.keys()&f.keys()),
        event_label_overlap=len({k[0] for k in p}&{k[0] for k in f}),
        site_code_date_overlap=len({k[1:3] for k in p}&{k[1:3] for k in f}))
    # Audit fish vectors independently of joint eligibility.
    for r in fa:
        vals=[num(x) for x in r[23:]]
        audit['fish_rows_with_missing_counts']+=int(any(x is None for x in vals))
        audit['fish_missing_category_values']+=sum(x is None for x in vals)
        audit['fish_explicit_zero_values']+=sum(x==0 for x in vals)
        audit['fish_noninteger_or_negative_values']+=sum(x is not None and (x<0 or x!=int(x)) for x in vals)
    out=[]
    for k in sorted(p.keys()&f.keys()):
        pp=p[k];ff=f[k]
        if len(ff)!=1:audit['duplicate_fish_key']+=1;continue
        if len(pp)!=5 or sorted(num(r[6]) or -1 for r,xy in pp)!=[1,2,3,4,5]:
            audit['plant_not_five_distinct_quadrats']+=1;continue
        fr,xy=ff[0]
        if any(max(abs(a-b) for a,b in zip(px,xy))>1e-6 for r,px in pp):
            audit['coordinate_disagreement']+=1;continue
        audit['exact_join_five_quadrat_events']+=1
        cov=[num(r[10]) for r,_ in pp]
        if any(x is None or not 0<=x<=100 for x in cov):audit['invalid_total_cover']+=1;continue
        positive=np.array(cov)>0
        if not positive.any():audit['no_positive_cover_quadrat']+=1;continue
        hs=[num(r[25]) for r,_ in pp]
        if any(hs[i] is None or hs[i]<0 for i in range(5) if positive[i]):
            audit['missing_positive_quadrat_height']+=1;continue
        de,vi=num(fr[17]),num(fr[18])
        if de is None or vi is None or de<0 or vi<0:audit['invalid_depth_visibility']+=1;continue
        counts=[num(x) for x in fr[23:]]
        if any(x is None or x<0 or x!=int(x) for x in counts):audit['incomplete_fish_vector']+=1;continue
        aa=[num(r[11]) for r,_ in pp];ee=[num(r[12]) for r,_ in pp]
        cover=float(np.mean(cov));height=float(np.mean([hs[i] for i in range(5) if positive[i]]))
        out.append({'event':k[0],'code':k[1],'date':k[2],'country':k[3],'area':k[4],'site':k[5],'season':k[6],
            'xy':xy,'occupancy':float(positive.mean()),'cover':cover,'height':height,'depth':de,'visibility':vi,
            'fishing':normalized(fr[14]),'protection':normalized(fr[15]),
            'algae':float(np.mean(aa)) if all(x is not None and 0<=x<=100 for x in aa) else None,
            'epiphytes':float(np.mean(ee)) if all(x is not None and 0<=x<=100 for x in ee) else None,
            'maxn_sum':sum(counts),'richness':sum(x>0 for x in counts)})
    audit['retained_events']=len(out)
    return out,dict(audit)
def site(r):return (r['country'],r['area'],r['site'])
def stratum(r):return site(r)+(r['season'],)
def support(rows):
    return {'events':len(rows),'countries':len({r['country'] for r in rows}),'sites':len({site(r) for r in rows}),
        'site_seasons':len({stratum(r) for r in rows}),
        'country_counts':dict(C.Counter(r['country'] for r in rows)),
        'unique_coordinate_dates':len({(r['country'],r['xy'],r['date']) for r in rows}),
        'unique_coordinates':len({(r['country'],r['xy']) for r in rows}),
        'all_positive_events':sum(r['occupancy']==1 for r in rows),
        'zero_fish_index':sum(r['maxn_sum']==0 for r in rows)}
def group_weights(rows,fn):
    c=C.Counter((r['country'],fn(r)) for r in rows)
    g=C.Counter(k[0] for k in c)
    return np.array([1/(len(g)*g[r['country']]*c[(r['country'],fn(r))]) for r in rows])
def raw_x(rows,extra=False):
    fields=['depth','visibility','occupancy','cover','height']+(['algae','epiphytes'] if extra else [])
    X=np.array([[r[f] for f in fields] for r in rows],float)
    for f in ('depth','visibility','height'):X[:,fields.index(f)]=np.log1p(X[:,fields.index(f)])
    return X,fields
def regression(rows,extra=False,min_group=4):
    if extra:rows=[r for r in rows if r['algae'] is not None and r['epiphytes'] is not None]
    g=C.Counter(stratum(r) for r in rows);rows=[r for r in rows if g[stratum(r)]>=min_group]
    s=support(rows)
    if s['countries']<2 or s['site_seasons']<3 or len(rows)<15:return s|{'status':'STOP_support'}
    X,fields=raw_x(rows,extra);Y=np.log1p(np.array([[r['maxn_sum'],r['richness']] for r in rows],float))
    for k in sorted({stratum(r) for r in rows}):
        i=np.array([stratum(r)==k for r in rows]);X[i]-=X[i].mean(0);Y[i]-=Y[i].mean(0)
    w=group_weights(rows,stratum);sd=np.sqrt(w@(X*X));keep=sd>1e-10
    if not all(keep[fields.index(x)] for x in ('cover','height')):return s|{'status':'STOP_no_structure_variation'}
    X=X[:,keep]/sd[keep];names=[x for x,v in zip(fields,keep) if v]
    if extra:
        # Fixed stratum removes invariant management; varying categories explicit.
        for f in ('fishing','protection'):
            for v in sorted({r[f] for r in rows})[1:]:
                a=np.array([r[f]==v for r in rows],float)
                for k in sorted({stratum(r) for r in rows}):
                    i=np.array([stratum(r)==k for r in rows]);a[i]-=a[i].mean()
                if w@(a*a)>1e-10 and np.linalg.matrix_rank(np.c_[X,a])>np.linalg.matrix_rank(X):X=np.c_[X,a];names.append(f+':'+v)
    if np.linalg.matrix_rank(X)<X.shape[1] or len(rows)-s['site_seasons']-X.shape[1]<10:return s|{'status':'STOP_rank'}
    B=np.linalg.lstsq(X*np.sqrt(w[:,None]),Y*np.sqrt(w[:,None]),rcond=None)[0]
    return s|{'status':'estimated','adequate_support':s['countries']>=4 and s['site_seasons']>=10 and len(rows)>=50,
        'within_sd':dict(zip(fields,map(float,sd))),'coefficients':{y:dict(zip(names,map(float,B[:,j]))) for j,y in enumerate(('maxn_sum','richness'))}}
def predictions(rows,hold):
    groups=sorted({hold(r) for r in rows});logs=[]
    if len(groups)<4:return {'status':'STOP_hold_groups','groups':len(groups)}
    for g in groups:
        tr=[r for r in rows if hold(r)!=g];te=[r for r in rows if hold(r)==g]
        if len(tr)<30 or len({r['country'] for r in tr})<2:continue
        A,fields=raw_x(tr);B,_=raw_x(te);w=group_weights(tr,site);mu=w@A;sd=np.sqrt(w@((A-mu)**2))
        sd[sd<1e-10]=1
        A=(A-mu)/sd;B=(B-mu)/sd
        for s in sorted({r['season'] for r in tr})[1:]:
            A=np.c_[A,np.array([r['season']==s for r in tr],float)]
            B=np.c_[B,np.array([r['season']==s for r in te],float)]
        Y=np.log1p(np.array([[r['maxn_sum'],r['richness']] for r in tr],float));Z=np.log1p(np.array([[r['maxn_sum'],r['richness']] for r in te],float))
        errors=[]
        for add in (False,True):
            cols=[i for i in range(A.shape[1]) if add or i not in (3,4)]
            X=np.c_[np.ones(len(tr)),A[:,cols]];V=np.c_[np.ones(len(te)),B[:,cols]]
            ww=w*len(tr);P=np.eye(X.shape[1]);P[0,0]=0
            beta=np.linalg.solve(X.T@(ww[:,None]*X)+P,X.T@(ww[:,None]*Y))
            pred=np.maximum(V@beta,0)
            errors.append(np.mean((Z-pred)**2,axis=0))
        logs.append({'group':str(g),'events':len(te),'base':errors[0].tolist(),'structure':errors[1].tolist()})
    if not logs:return {'status':'STOP_no_folds'}
    a=np.mean([z['base'] for z in logs],axis=0);b=np.mean([z['structure'] for z in logs],axis=0)
    return {'status':'estimated','groups':len(logs),'events':sum(z['events'] for z in logs),
        'endpoints':['maxn_sum','richness'],'base_mse':a.tolist(),'structure_mse':b.tolist(),
        'skill':[(1-y/x) if x>0 else None for x,y in zip(a,b)],'folds':logs}
def main():
    ph,pa,pm=get(DOIS['plant']);fh,fa,fm=get(DOIS['fish'])
    # Preserve source diagnostics even if schema or join gate fails.
    out={'sources':{'plant':pm,'fish':fm},'status':'source_retrieved','panels':{}}
    def save():
        (O/'results.json').write_text(json.dumps(out,allow_nan=False,indent=2,ensure_ascii=False)+'\n')
    print('INDO_SOURCE '+json.dumps({'plant':pm,'fish':{**fm,'header':fm['header'][:30]+fm['header'][-10:]}},ensure_ascii=False),flush=True)
    save()
    try:rows,q=join(ph,pa,fh,fa)
    except Exception as e:
        out['status']='STOP_schema';out['error']=repr(e);save()
        print('INDO_JSON '+json.dumps(out,allow_nan=False,ensure_ascii=False),flush=True);return
    out['join_audit']=q;out['joined_support']=support(rows)
    for name,rr in [('full_occupancy',[r for r in rows if r['occupancy']==1]),('any_positive',rows)]:
        out['panels'][name]={'support':support(rr),'within':regression(rr),'context_sensitivity':regression(rr,True),
            'leave_country_out':{c:regression([r for r in rr if r['country']!=c]) for c in sorted({r['country'] for r in rr})},
            'held_site':predictions(rr,site),'held_country':predictions(rr,lambda r:r['country'])}
    out['status']='EXECUTED' if rows else 'STOP_no_joined_rows'
    out['limits']=['Cross-sectional, not temporal recovery; exact event/site/date/coordinates, no missing count imputation. Sum MaxN is a relative observation index, not simultaneous or absolute abundance. Categories may include unidentified or mixed ranks. No per-deployment duration verified.','Within site-season comparisons and held-group forecasts are descriptive associations, with potential camera detectability, fishing, habitat, and protocol confounding. No causal inference or independent significance.']
    save();print('INDO_JSON '+json.dumps({**out,'sources':{'plant':pm,'fish':{**fm,'header':fm['header'][:30]+fm['header'][-10:]}}},allow_nan=False,ensure_ascii=False),flush=True)
if __name__=='__main__':main()
