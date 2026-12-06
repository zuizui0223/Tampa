#!/usr/bin/env python3
"""Global conditional configuration of seagrass marine ecoregion ranges."""
import collections as C,csv,hashlib,importlib.util,io,json,math,re
from pathlib import Path
import numpy as np
from rasterio.features import geometry_mask
from scipy.stats import spearmanr
sp=importlib.util.spec_from_file_location('src',Path(__file__).with_name('243_global_seed_climate.py'))
m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('global_range_spread');O.mkdir(exist_ok=True)
R=1999
def regions():
    cl,meta=m.climate();assert meta['sha256']=='5bcb7c974b5e440466d477d209b02fa538a41f173cebe9611ab6e729c130c346',meta
    reg,geo=m.regions(cl);assert geo['sha256']=='910efd1e74a51105c0917c60182ce52c6570a207fac5087ceec238bc94a47b07',geo
    temp,amp,winter,ok,w,trans=cl
    features=json.loads((m.O/'meow.geojson').read_text())['features']
    for f in features:
        k=m.norm(f['properties']['ECOREGION'])
        if k not in reg or not reg[k]['n_ocean_cells']:continue
        mask=geometry_mask([f['geometry']],out_shape=ok.shape,transform=trans,invert=True)&ok
        i,j=np.where(mask);lat=np.deg2rad(trans.f+(i+.5)*trans.e);lon=np.deg2rad(trans.c+(j+.5)*trans.a)
        v=np.stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)],1)
        a=np.average(v,axis=0,weights=np.broadcast_to(w,mask.shape)[mask])
        assert np.linalg.norm(a)>.001
        reg[k]['xyz']=(a/np.linalg.norm(a)).tolist()
    return {k:v for k,v in reg.items() if 'xyz' in v},meta,geo
def numeric(s):
    s=s.strip().replace(',','.')
    return float(s) if re.fullmatch(r'\d+(?:\.\d+)?',s) and float(s)>0 else None
def seed_traits():
    url='https://lifesciences.datastations.nl/api/access/datafile/30876?format=original'
    raw=m.get(url,2000000);sha=hashlib.sha256(raw).hexdigest()
    assert sha=='815938f53f2960b8f3c87ba8a8fea0686f5d95bb7d4c674ccb49995717d5b03a',sha
    try:s=raw.decode('utf-8-sig')
    except UnicodeDecodeError:s=raw.decode('cp1252')
    a=list(csv.reader(io.StringIO(s),delimiter=';'))
    assert a[1][:7]==['Species number','Family','Species','Life cycle period yr','Above-ground seed-release','Potential seed production','Determination of potential seed production']
    out={};bad=[]
    for r in a[2:]:
        if len(r)<7 or not re.fullmatch(r'[A-Z][a-z]+ [a-z]+',r[2].strip()):
            if any(x.strip() for x in r):bad.append(r[:7])
            continue
        s=r[2].strip();assert s not in out
        out[s]={'seed':numeric(r[5]),'seed_raw':r[5],'method':r[6].strip(),'life':numeric(r[3])}
    return out,{'sha256':sha,'url':url,'valid_names':len(out),'excluded_rows':bad}
def make_panel(ranges,reg,seed,width,offset,coverage,pool_mode):
    keys=sorted(reg);ix={k:i for i,k in enumerate(keys)}
    observed={m.norm(k) for x in ranges for k in x['ecoregion_list']}
    pool=[k for k in keys if pool_mode=='all' or k in observed]
    B=lambda k:(reg[k]['realm'],math.floor((reg[k]['mean_sst']+offset)/width),math.floor((reg[k]['seasonality']+offset)/width))
    pools=C.defaultdict(list)
    for k in pool:pools[B(k)].append(ix[k])
    xyz=np.array([reg[k]['xyz'] for k in keys]);dist=6371.0088*np.arccos(np.clip(xyz@xyz.T,-1,1));np.fill_diagonal(dist,0.)
    provinces=[(reg[k]['realm'],reg[k]['province']) for k in keys];pcode={p:i for i,p in enumerate(sorted(set(provinces)))}
    pc=np.array([pcode[p] for p in provinces])
    rng=np.random.default_rng(20261206);rows=[];excluded=[]
    for x in sorted(ranges,key=lambda q:q['species']):
        kk=[m.norm(k) for k in x['ecoregion_list']];matched=[k for k in kk if k in reg]
        sp=x['species'];cov=len(matched)/len(kk) if kk else 0
        if cov<coverage-1e-10 or len(matched)<3:
            excluded.append({'species':sp,'why':'coverage_or_n','matched':len(matched),'coverage':cov});continue
        groups=C.defaultdict(list)
        for k in matched:groups[B(k)].append(ix[k])
        n=len(matched);movable=sum(len(v) for b,v in groups.items() if len(pools[b])>len(v))
        if movable<2:
            excluded.append({'species':sp,'why':'fixed_or_one_movable','n':n});continue
        a=[];draw=[];realm=[]
        for b,v in sorted(groups.items()):
            pp=np.array(pools[b]);assert set(v)<=set(pp) and len(pp)>=len(v)
            if len(pp)==len(v):s=np.tile(pp,(R,1))
            else:s=pp[np.argsort(rng.random((R,len(pp))),axis=1)[:,:len(v)]]
            a.extend(v);draw.append(s);realm.extend([b[0]]*len(v))
        a=np.asarray(a);draw=np.concatenate(draw,axis=1)
        ii,jj=np.triu_indices(n,k=1);re=np.asarray(realm);same=re[ii]==re[jj];ii,jj=ii[same],jj[same]
        if len(ii)==0:
            excluded.append({'species':sp,'why':'no_within_realm_pair','n':n});continue
        obs=float(dist[a[ii],a[jj]].mean())
        # chunk pair calculations to bound memory.
        sims=np.zeros(R)
        for start in range(0,len(ii),256):
            i,j=ii[start:start+256],jj[start:start+256]
            sims+=dist[draw[:,i],draw[:,j]].sum(1)
        sims/=len(ii)
        mu=float(sims.mean());sd=float(sims.std())
        if obs<=0 or mu<=0 or sd<=1e-8:
            excluded.append({'species':sp,'why':'degenerate_distance','n':n});continue
        op=len(set(pc[a]));npv=np.array([len(set(pc[v])) for v in draw])
        t=seed.get(sp,{})
        rows.append({'species':sp,'genus':x['genus'],'family':x['family'],'n':n,'coverage':cov,'realms':len(set(realm)),
            'movable':movable,'candidate_regions':sum(len(pools[b]) for b in groups),'pair_count':len(ii),
            'observed_km':obs,'expected_km':mu,'log_spread':math.log(obs/mu),'z':(obs-mu)/sd,
            'null95_km':np.quantile(sims,[.025,.975]).tolist(),'conditional_lower_p':float((1+(sims<=obs).sum())/(R+1)),
            'province_observed':op,'province_expected':float(npv.mean()),'province_difference':float(op-npv.mean()),
            'generation':x['generation_years'],'seed':t.get('seed'),'seed_method':t.get('method'),'life':t.get('life')})
    return rows,excluded,{'pool_regions':len(pool),'width':width,'offset':offset,'coverage':coverage,'pool_mode':pool_mode}
def desc(rr):
    if not rr:return {}
    g=C.defaultdict(list)
    for x in rr:g[x['genus']].append(x)
    gg={k:{'species':len(v),'mean_log_spread':float(np.mean([z['log_spread'] for z in v])),
        'mean_province_difference':float(np.mean([z['province_difference'] for z in v]))} for k,v in g.items()}
    return {'species':len(rr),'genera':len(g),'compact_species':sum(r['log_spread']<0 for r in rr),
        'below_conditional_95':sum(r['observed_km']<r['null95_km'][0] for r in rr),
        'equal_genus_log_spread':float(np.mean([x['mean_log_spread'] for x in gg.values()])),
        'equal_genus_ratio':float(np.exp(np.mean([x['mean_log_spread'] for x in gg.values()]))),
        'equal_genus_province_diff':float(np.mean([x['mean_province_difference'] for x in gg.values()])),
        'by_genus':gg,'leave_genus_log_spread':{k:float(np.mean([x['mean_log_spread'] for h,x in gg.items() if h!=k])) for k in gg if len(gg)>1}}
def fit(rr,traits,joint=False):
    r=[x for x in rr if all(x.get(t) is not None and x[t]>0 for t in traits)]
    gs=C.defaultdict(list)
    for x in r:gs[x['genus']].append(x)
    support={g:v for g,v in gs.items() if len(v)>=2 and all(len({x[t] for x in v})>=2 for t in traits)}
    a=[x for v in support.values() for x in v]
    f=lambda x,t:math.log10(x[t]) if t=='seed' else math.log2(x[t])
    pooled={}
    for t in traits:
        if len(r)>=3 and len({x[t] for x in r})>1:
            c=spearmanr([x[t] for x in r],[x['log_spread'] for x in r]).statistic
            pooled[t]=float(c) if np.isfinite(c) else None
    res={'complete_species':len(r),'complete_genera':len(gs),'within_species':len(a),'within_genera':len(support),
        'group_support':{g:len(v) for g,v in support.items()},'pooled_spearman_descriptive':pooled}
    if len(a)<(15 if joint else 12) or len(support)<(4 if joint else 3):
        return res|{'status':'STOP_support'}
    def calc(z):
        groups=C.defaultdict(list)
        for x in z:groups[x['genus']].append(x)
        X=[];Y=[];W=[]
        for g,v in groups.items():
            M=np.array([[f(x,t) for t in traits]+[math.log(x['n']),x['realms']] for x in v],float)
            y=np.array([x['log_spread'] for x in v]);M-=M.mean(0);y-=y.mean()
            X.extend(M);Y.extend(y);W.extend([1/len(v)]*len(v))
        X,Y,W=np.array(X),np.array(Y),np.array(W)
        X*=np.sqrt(W[:,None]);Y*=np.sqrt(W)
        use=list(range(len(traits)));rank=np.linalg.matrix_rank(X[:,use])
        if rank<len(traits):return None
        for i in range(len(traits),X.shape[1]):
            q=np.linalg.matrix_rank(X[:,use+[i]])
            if q>rank:rank=q;use.append(i)
        # If a nuisance is collinear with primary terms, dropping it makes interpretation invalid.
        A=X[:,len(traits):];B=X[:,:len(traits)]
        if A.size:B=B-A@np.linalg.lstsq(A,B,rcond=1e-10)[0]
        if np.linalg.matrix_rank(B,tol=1e-9)<len(traits):return None
        v=np.linalg.lstsq(X[:,use],Y,rcond=1e-10)[0][:len(traits)]
        return dict(zip(traits,map(float,v)))
    b=calc(a)
    return res|{'status':'descriptive_estimated' if b else 'STOP_rank','within_coefficients':b,
        'leave_genus_out':{g:calc([x for x in a if x['genus']!=g]) for g in support if len(support)>2}}
def main():
    ranges,src,dis=m.source_tables();reg,cm,gm=regions();seed,sm=seed_traits()
    panels={}
    for width,offset,cov,pool in [(3,0,1.,'observed'),(2,0,1.,'observed'),(4,0,1.,'observed'),(3,1.5,1.,'observed'),(3,0,.8,'observed'),(3,0,1.,'all')]:
        label=f'{width}|{offset}|{cov}|{pool}'
        rr,excluded,config=make_panel(ranges,reg,seed,width,offset,cov,pool)
        no_seedling=[x for x in rr if 'seedling' not in (x.get('seed_method') or '').lower()]
        reported=[x for x in no_seedling if 'reported' in (x.get('seed_method') or '').lower()]
        panels[label]={'config':config,'range':desc(rr),'traits':{t:fit(rr,[t]) for t in ['seed','generation','life']},
           'seed_no_seedling':fit(no_seedling,['seed']),'seed_reported_only':fit(reported,['seed']),
           'joint':fit(rr,['seed','generation'],True),'excluded':excluded,'rows':rr}
    data={'sources':src|{'noaa':cm,'meow':gm,'seed':sm},'range_count_disagreement':dis,'panels':panels,
        'limits':['Mapped range ecoregion lists, not actual occupancy; conditional pool is observed listed ecoregions or all valid MEOW; no coastal habitat or currents. Climate bins are descriptive constraints, range and phylogeny dependent.','Potential seed number is compiled maximum or calculated, not realized seed export or dispersal. Generation time not clone longevity. Within-genus estimates descriptive, no phylogenetic causality.']}
    (O/'results.json').write_text(json.dumps(data,indent=2,allow_nan=False,ensure_ascii=False)+'\n')
    print('RANGE_SPREAD_JSON '+json.dumps({**data,'panels':{k:{x:y for x,y in z.items() if x not in ('rows','excluded')} for k,z in panels.items()}},allow_nan=False),flush=True)
if __name__=='__main__':main()
