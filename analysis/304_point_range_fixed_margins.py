#!/usr/bin/env python3
"""Point records and mapped ranges: geographic configuration at fixed climate/region margins."""
import collections as C,csv,hashlib,importlib.util,io,json,math,re,zipfile,xml.etree.ElementTree as E
from pathlib import Path
import numpy as np
from shapely.geometry import shape,Point
from shapely import make_valid
from shapely.strtree import STRtree
sp=importlib.util.spec_from_file_location('range303',Path(__file__).with_name('303_global_range_spread_strategies.py'))
m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('point_range_fixed_margins');O.mkdir(exist_ok=True)
URLS=['https://obis-open-data.s3.amazonaws.com/dwca/1d6d38fe-c3a8-4195-aae3-65b4fdd10296.zip','https://www.dassh.ac.uk/ipt/archive.do?r=seagrassspotter&v=1.1']
def term(s):return s.rsplit('/',1)[-1]
def kind(x):return x.tag.rsplit('}',1)[-1]
def table(z,node):
    files=[x.text for x in node.iter() if kind(x)=='location']
    assert len(files)==1,files
    file=files[0];assert file in z.namelist(),(file,z.namelist())
    fd={term(x.attrib['term']):int(x.attrib['index']) for x in node if kind(x)=='field' and 'term' in x.attrib and 'index' in x.attrib}
    default={term(x.attrib['term']):x.attrib['default'] for x in node if kind(x)=='field' and 'term' in x.attrib and 'default' in x.attrib}
    ids=[(kind(x),int(x.attrib['index'])) for x in node if kind(x) in ('id','coreid')]
    delim=node.attrib.get('fieldsTerminatedBy','\\t').replace('\\t','\t')
    quote=node.attrib.get('fieldsEnclosedBy','"') or '"'
    enc=node.attrib.get('encoding','UTF-8')
    assert len(delim)==1 and len(quote)==1
    out=[]
    with z.open(file) as f:
        r=csv.reader(io.TextIOWrapper(f,encoding=enc,newline=''),delimiter=delim,quotechar=quote)
        for _ in range(int(node.attrib.get('ignoreHeaderLines',0))):next(r)
        for a in r:
            if not a or not any(a):continue
            assert max(list(fd.values())+[i for k,i in ids],default=0)<len(a),(file,len(a))
            x=default|{k:a[i] if a[i] else default.get(k,'') for k,i in fd.items()}|{'_'+k:a[i] for k,i in ids}
            out.append(x)
    return out,{'file':file,'fields':sorted(fd),'defaults':sorted(default),'rows':len(out),'rowType':node.attrib.get('rowType')}
def source():
    errs=[]
    for u in URLS:
        try:
            raw=m.m.get(u,100_000_000)
            with zipfile.ZipFile(io.BytesIO(raw)) as z:
                assert sum(x.file_size for x in z.infolist())<600_000_000
                meta=next(x for x in z.namelist() if x.rsplit('/',1)[-1]=='meta.xml')
                root=E.fromstring(z.read(meta));core=next(x for x in root if kind(x)=='core')
                ext=[x for x in root if kind(x)=='extension']
                # EML provider identity check, no contributor fields saved.
                emls=[x for x in z.namelist() if x.lower().endswith('eml.xml')]
                eml=z.read(emls[0]).decode('utf-8',errors='replace') if emls else ''
                assert 'seagrassspotter' in eml.lower() or 'seagrassspotter' in u.lower() or '1d6d38fe-c3a8-4195-aae3-65b4fdd10296' in u
                a,ca=table(z,core)
                if term(core.attrib['rowType']).lower()=='occurrence':r=a;ea=None
                elif term(core.attrib['rowType']).lower()=='event':
                    ex=next(x for x in ext if term(x.attrib['rowType']).lower()=='occurrence')
                    b,ea=table(z,ex)
                    event={x['_id']:x for x in a};assert len(event)==len(a)
                    assert all(x['_coreid'] in event for x in b)
                    r=[event[x['_coreid']]|{k:v for k,v in x.items() if v!=''} for x in b]
                else:raise ValueError(core.attrib['rowType'])
                assert len(r)>1000
                return r,{'url':u,'bytes':len(raw),'sha256':hashlib.sha256(raw).hexdigest(),'core':ca,'occ_extension':ea,'prior_errors':errs}
        except Exception as e:errs.append({'url':u,'reason':repr(e)})
    raise RuntimeError(errs)
def num(s):
    try:
        a=float(s)
        return a if math.isfinite(a) else None
    except (ValueError,TypeError):return None
def points(raw,ranges,reg):
    names={x['species'] for x in ranges};q=C.Counter();a=[]
    geom=[];keys=[]
    for f in json.loads((m.m.O/'meow.geojson').read_text())['features']:
        k=m.m.norm(f['properties']['ECOREGION'])
        if k not in reg or not f['geometry']:continue
        g=shape(f['geometry'])
        if not g.is_valid:g=make_valid(g);q['repaired_region_geometries']+=1
        if g.is_empty:continue
        geom.append(g);keys.append(k)
    tree=STRtree(geom)
    for x in raw:
        q['raw_rows']+=1
        status=x.get('occurrenceStatus','').strip().lower()
        q['status:'+status]+=1
        if status not in ('present',''):continue
        rank=x.get('taxonRank','').strip().lower()
        if rank not in ('species',''):q['non_species_rank']+=1;continue
        name=' '.join(x.get('scientificName','').split());pref=' '.join(name.split()[:2])
        if name in names:sp=name
        elif rank=='species' and pref in names:sp=pref;q['author_suffix_stripped']+=1
        else:q['name_unmatched']+=1;continue
        lat,lon=num(x.get('decimalLatitude')),num(x.get('decimalLongitude'))
        if lat is None or lon is None or not -90<=lat<=90 or not -180<=lon<=180 or (lat==0 and lon==0):
            q['invalid_coords']+=1;continue
        yr=x.get('eventDate','') or x.get('year','')
        ma=re.match(r'^(\d{4})',yr.strip())
        if not ma or not 2004<=int(ma.group(1))<=2026:q['invalid_or_outside_date']+=1;continue
        year=int(ma.group(1))
        unc=num(x.get('coordinateUncertaintyInMeters'))
        if unc is not None and unc<0:q['negative_uncertainty']+=1;continue
        matches=tree.query(Point(lon,lat),predicate='covered_by')
        if len(matches)!=1:q['unmatched_region' if len(matches)==0 else 'ambiguous_region']+=1;continue
        k=keys[int(matches[0])]
        a.append({'species':sp,'region':k,'year':year,'unc':unc,'status_explicit':status=='present',
                  'cell':(math.floor((lat+90)*10),math.floor((lon+180)*10))})
        q['matched_points']+=1
    return a,dict(q)
def point_panel(a,after=2019,ncell=1,missing=False,implicit=False):
    c=C.defaultdict(set);e=C.defaultdict(set);n=0;st=C.Counter()
    for x in a:
        if x['year']<after:continue
        if not x['status_explicit'] and not implicit:continue
        if x['unc'] is None and not missing:continue
        if x['unc'] is not None and x['unc']>1000:continue
        c[x['species'],x['region']].add(x['cell']);e[x['region']].add(x['cell']);n+=1;st[x['species']]+=1
    d=C.defaultdict(set)
    for (s,r),v in c.items():
        if len(v)>=ncell:d[s].add(r)
    return dict(d),{k:len(v) for k,v in e.items()},{'records':n,'species_before_cell_gate':len(st),'species':len(d),'regions':len({r for v in d.values() for r in v}),'species_region_incidences':sum(map(len,d.values())),'distinct_species_region_cells':sum(map(len,c.values())),'after':after,'min_cells':ncell,'missing_uncertainty_allowed':missing,'implicit_presence_allowed':implicit}
def fixed_panel(d,reg,width=3,province=False,effort=None,complete=None):
    # Climate strata contain only the regions appearing in the incidence matrix.
    # Within-stratum row and column margins preserved exactly for all species.
    species=sorted(d);regions=sorted({r for v in d.values() for r in v})
    if len(species)<2 or len(regions)<3:return {'status':'STOP_small_matrix','species':len(species),'regions':len(regions)}
    ri={r:i for i,r in enumerate(regions)}
    B=lambda k:(reg[k]['realm'],math.floor(reg[k]['mean_sst']/width),math.floor(reg[k]['seasonality']/width))+( (reg[k]['province'],) if province else ())+( (int(math.floor(math.log2(max(1,effort.get(k,1))))),) if effort is not None else ())
    blocks=C.defaultdict(list)
    for r in regions:blocks[B(r)].append(ri[r])
    M=np.zeros((len(species),len(regions)),dtype=np.int16)
    for i,s in enumerate(species):
        M[i,[ri[r] for r in d[s]]]=1
    realm=np.array([reg[r]['realm'] for r in regions]);xyz=np.array([reg[r]['xyz'] for r in regions])
    dist=6371.0088*np.arccos(np.clip(xyz@xyz.T,-1,1));np.fill_diagonal(dist,0)
    dist*=realm[:,None]==realm[None,:]
    count=np.zeros(len(species))
    for z in sorted(set(realm)):
        v=M[:,realm==z].sum(1);count+=v*(v-1)/2
    eligible=(M.sum(1)>=3)&(count>0)
    if complete is not None:eligible&=np.array([s in complete for s in species])
    ids=np.flatnonzero(eligible)
    if len(ids)==0:return {'status':'STOP_no_eligible','species':len(species),'regions':len(regions)}
    def stat(A):
        Z=A[ids].astype(float);return (Z@dist*Z).sum(1)/2/count[ids]
    obs=stat(M)
    configs=[]
    for k,cols in sorted(blocks.items()):
        S=[set(np.flatnonzero(M[i,cols])) for i in range(len(species))]
        act=[i for i,v in enumerate(S) if v]
        configs.append((cols,S,act))
    allsim=[];chains=[]
    for chain in (0,1):
        rng=np.random.default_rng(2026120601+chain)
        work=[(cols,[v.copy() for v in ss],act) for cols,ss,act in configs]
        attempts=changed=0
        def sweep():
            nonlocal attempts,changed
            for cols,ss,act in work:
                n=len(act)
                if n<2 or len(cols)<2:continue
                for _ in range(n):
                    a,b=rng.integers(n,size=2)
                    if a==b:continue
                    i,j=act[a],act[b];x,y=ss[i],ss[j]
                    dx=x-y;dy=y-x
                    if not dx or not dy:continue
                    attempts+=1
                    u=sorted(dx|dy);r=rng.permutation(u);common=x&y
                    xn=common|set(r[:len(dx)]);yn=common|set(r[len(dx):])
                    if xn!=x:changed+=1
                    ss[i]=xn;ss[j]=yn
        for _ in range(100):sweep()
        sim=[]
        for _ in range(199):
            for _ in range(5):sweep()
            A=np.zeros_like(M)
            for cols,ss,act in work:
                for i,v in enumerate(ss):
                    if v:A[i,[cols[j] for j in v]]=1
                assert np.array_equal(A[:,cols].sum(0),M[:,cols].sum(0))
                assert np.array_equal(A[:,cols].sum(1),M[:,cols].sum(1))
            sim.append(stat(A))
        allsim.append(np.array(sim))
        chains.append({'chain':chain,'nontrivial_attempts':attempts,'changed_trades':changed})
    sims=np.concatenate(allsim,axis=0);mu=sims.mean(0)
    keep=(mu>0)&(obs>0)&(sims.std(0)>1e-7)
    if not keep.any():return {'status':'STOP_fixed_margins','matrix_species':len(species),'regions':len(regions),'eligible_before_variation':len(ids),'chains':chains}
    ids=ids[keep];obs=obs[keep];sims=sims[:,keep];mu=mu[keep]
    spp=[species[i] for i in ids];g=[x.split()[0] for x in spp]
    cnt=C.Counter(g);w=np.array([1/(len(cnt)*cnt[x]) for x in g])
    logratio=np.log(obs/mu);o=float(w@np.log(obs))
    # Distinct regional centroids imply positive distances for all scored taxa.
    assert (sims>0).all()
    sim_stat=np.log(sims)@w
    rows=[{'species':s,'genus':gg,'regions':int(M[i].sum()),'observed_km':float(a),'expected_km':float(b),'log_ratio':float(c),'conditional_null95':np.quantile(sims[:,j],[.025,.975]).tolist()}
          for j,(s,gg,i,a,b,c) in enumerate(zip(spp,g,ids,obs,mu,logratio))]
    return {'status':'estimated','matrix_species':len(species),'regions':len(regions),'strata':len(blocks),'incidences':int(M.sum()),'eligible_before_variation':int(eligible.sum()),'species':len(rows),'genera':len(cnt),
        'compact':int((logratio<0).sum()),'below_null_2p5':sum(x['observed_km']<x['conditional_null95'][0] for x in rows),
        'equal_genus_ratio':float(np.exp(w@logratio)),
        'conditional_lower_tail':float((1+(sim_stat<=o+1e-12).sum())/(len(sim_stat)+1)),
        'chain_ratios':[float(np.exp(w@np.log(obs/sims[j*199:(j+1)*199].mean(0)))) for j in (0,1)],
        'chains':chains,'rows':rows}
def common(a,b):
    if a.get('status')!='estimated' or b.get('status')!='estimated':return None
    x={r['species']:r for r in a['rows']};y={r['species']:r for r in b['rows']};sp=sorted(x.keys()&y.keys())
    if not sp:return None
    g=C.Counter(x[s]['genus'] for s in sp);w=np.array([1/(len(g)*g[x[s]['genus']]) for s in sp])
    return {'species':len(sp),'genera':len(g),'mapped_ratio':float(np.exp(w@np.array([x[s]['log_ratio'] for s in sp]))),'point_ratio':float(np.exp(w@np.array([y[s]['log_ratio'] for s in sp])))}
def main():
    ranges,src,dis=m.m.source_tables();reg,cm,gm=m.regions()
    d={x['species']:{m.m.norm(k) for k in x['ecoregion_list'] if m.m.norm(k) in reg} for x in ranges}
    complete={x['species'] for x in ranges if len(d[x['species']])==len(x['ecoregion_list'])}
    out={'mapped':fixed_panel(d,reg,complete=complete),'mapped_province':fixed_panel(d,reg,province=True,complete=complete)}
    # Preserve mapped result even if public point archive acquisition or schema fails.
    def save(status,meta=None,qc=None,err=None):
        result={'status':status,'point_source':meta,'point_qc':qc,'error':err,'panels':out,'shared_species':common(out['mapped'],out.get('point_primary',{})),'limits':['Observed ecoregion incidence is not true absence, spatial effort or connectivity. Mapped and point data may share records. Fixed margins preserve incidence and regional richness; climate and province strata coarse. Curveball chains have no formal mixing guarantee; conditional tail is not independent population p.']}
        (O/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False,ensure_ascii=False)+'\n')
        print('POINT_MARGIN_JSON '+json.dumps({**result,'panels':{k:{x:y for x,y in z.items() if x!='rows'} for k,z in out.items()}},allow_nan=False),flush=True)
    try:raw,meta=source();a,qc=points(raw,ranges,reg)
    except Exception as e:save('STOP_point_source',err=repr(e));return
    try:
        d,e,p=point_panel(a);out['point_primary']=fixed_panel(d,reg)|{'point_support':p}
        out['point_province']=fixed_panel(d,reg,province=True)|{'point_support':p}
        out['point_effort_proxy']=fixed_panel(d,reg,effort=e)|{'point_support':p}
        for w in (2,4):out['point_bins_'+str(w)]=fixed_panel(d,reg,width=w)|{'point_support':p}
        for label,kwargs in [('point_3cells',{'ncell':3}),('point_all_years',{'after':2004}),('point_missing_uncertainty',{'missing':True}),('point_implicit_presence',{'implicit':True})]:
            d,e,p=point_panel(a,**kwargs);out[label]=fixed_panel(d,reg)|{'point_support':p}
        save('EXECUTED',meta,qc)
    except Exception as e:save('STOP_point_analysis',meta,qc,repr(e));raise
if __name__=='__main__':main()
