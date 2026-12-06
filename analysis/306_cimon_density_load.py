#!/usr/bin/env python3
"""306: factorial eelgrass thinning and animal load at two denominators.
Cimon et al. 2021, PANGAEA.930967/931117/931119.
Compare arithmetic cell means on exact sample support; no synthetic observations.
"""
import collections as C,csv,hashlib,io,itertools,json,math,re,urllib.request as U
from pathlib import Path
import numpy as np
O=Path('cimon_density_load');O.mkdir(exist_ok=True)
DOI={'fauna':'930967','mass':'931117','density':'931119'}
def fetch(i):
    url=f'https://doi.pangaea.de/10.1594/PANGAEA.{i}?format=textfile'
    with U.urlopen(U.Request(url,headers={'User-Agent':'Seagrass research reproducibility/1.0','Accept-Encoding':'identity'}),timeout=60) as r:b=r.read(2_000_001)
    assert len(b)<2_000_001
    s=b.decode('utf-8-sig');assert '*/' in s and i in s.split('*/')[0]
    rows=list(csv.reader(io.StringIO(s.split('*/',1)[1].strip('\r\n')),delimiter='\t'))
    h=rows[0];a=rows[1:];assert all(len(x)==len(h) for x in a)
    (O/(i+'.tsv')).write_bytes(b)
    return a,h,{'doi':'10.1594/PANGAEA.'+i,'sha256':hashlib.sha256(b).hexdigest(),'rows':len(a),'header':h,'examples':a[:2]}
def num(s):
    try:
        v=float(s);return v if math.isfinite(v) and v>=0 else None
    except (ValueError,TypeError):return None
def col(h,k):
    z=[i for i,x in enumerate(h) if x.strip()==k or x.strip().startswith(k+' [') or x.strip().startswith(k+' (')]
    assert len(z)==1,(k,h)
    return z[0]
def parse(a,h,typ):
    fields={k:col(h,k) for k in ('Date/Time','Sample label','Density','Nutrient','Shade','Treat','Period','Plot')}
    if typ=='fauna':
        # Published metadata lists 29 animal categories after Plot.
        ix=list(range(fields['Plot']+1,len(h)));assert len(ix)==29,(len(ix),h)
    else:
        ix=[i for i in range(len(h)) if i not in fields.values()]
        # Mass/density sources have no coordinate fields per provider metadata.
        assert len(ix)==1,(ix,h)
    out={};qc=C.Counter()
    for x in a:
        d={k:x[i].strip() for k,i in fields.items()}
        t=d['Period'].upper().replace(' ','')
        assert t in ('T0','T1','T2','T3','0','1','2','3'),d
        p=int(t[-1]);den=d['Density'].lower();n=d['Nutrient'].lower();s=d['Shade'].lower()
        assert den in ('ambient','reduced') and n in ('natural','enriched') and s in ('no','yes'),d
        assert d['Plot'] and d['Sample label'] and d['Date/Time']
        key=(d['Plot'],p)
        vals=[num(x[i]) for i in ix]
        if any(v is None for v in vals):qc['incomplete_values']+=1;continue
        if typ=='fauna':assert all(v==round(v) for v in vals)
        assert key not in out,(typ,key)
        out[key]={'plot':d['Plot'],'period':p,'cell':(int(den=='reduced'),int(n=='enriched'),int(s=='yes')),'label':d['Sample label'],'date':d['Date/Time'],'values':vals}
    return out,dict(qc),[h[i] for i in ix]
def rare(v,k):
    n=int(sum(v))
    if n<k:return None
    den=math.comb(n,k)
    return sum(1-(math.comb(n-int(c),k)/den if n-int(c)>=k else 0.) for c in v if c)
def describe(f,m,d):
    a=[];qc=C.Counter()
    for k in sorted(set(f)&set(m)):
        x,y=f[k],m[k]
        if x['cell']!=y['cell'] or x['date']!=y['date'] or x['label']!=y['label']:qc['key_disagreement']+=1;continue
        c=x['values'];w=y['values'][0];N=sum(c)
        if w<=0:qc['nonpositive_host_mass']+=1;continue
        z=d.get(k)
        if z and z['cell']!=x['cell']:raise ValueError('density treatment disagreement')
        a.append({'plot':k[0],'period':k[1],'cell':x['cell'],'count':N,'host_mass':w,'rich':sum(v>0 for v in c),'counts':c,'density':z['values'][0] if z else None,'rare10':rare(c,10),'rare20':rare(c,20)})
    return a,dict(qc)
def pack(rows):
    # Balanced cells require the same unique plots across all three dates.
    cells=C.defaultdict(list)
    by=C.defaultdict(dict)
    for r in rows:
        by[(r['cell'],r['plot'])][r['period']]=r
    for (c,k),z in by.items():
        if set(z)!={1,2,3}:continue
        cells[c].append([z[t] for t in (1,2,3)])
    assert set(cells)==set(itertools.product((0,1),repeat=3)),list(cells)
    assert min(map(len,cells.values()))>=3,{str(k):len(v) for k,v in cells.items()}
    return cells
def estimate(cells):
    # Sample-level means over each cell, then equal weight over remaining
    # randomized factors. Ratio-of-means per host gram ensures accounting
    # identity, unlike mean of individual ratios.
    cs=sorted(cells);K=3999
    rng=np.random.default_rng(306)
    fields=('host_mass','count','rich')
    X=[];Q=[]
    for k in cs:
        r=cells[k]
        a=np.array([[[x[y] for y in fields]+x['counts'] for x in p] for p in r],float)
        idx=rng.integers(len(a),size=(K,len(a)))
        X.append(np.concatenate([a.mean(0)[None,:,:],a[idx].mean(1)],axis=0))
        Q.append({str(t):{'plot_n':len(r),'density_mean':float(np.mean([p[t-1]['density'] for p in r])) if all(p[t-1]['density'] is not None for p in r) else None,
          'rare10_support':sum(p[t-1]['rare10'] is not None for p in r),'rare10_mean':float(np.mean([p[t-1]['rare10'] for p in r if p[t-1]['rare10'] is not None])) if any(p[t-1]['rare10'] is not None for p in r) else None} for t in (1,2,3)})
    a=np.stack(X,axis=1) # draws, cell, period, endpoint
    out={}
    for i,name in enumerate(('thinning','nutrient','shading')):
        z=a[:,[j for j,c in enumerate(cs) if c[i]==0]].mean(1);v=a[:,[j for j,c in enumerate(cs) if c[i]==1]].mean(1)
        # Ratio of means: animals per bag = plant mass per bag x animals/g.
        rat=v[:,:,:3]/z[:,:,:3];load=rat[:,:,1]/rat[:,:,0]
        p=np.concatenate([rat,load[:,:,None]],axis=2)
        metrics=('plant_mass_per_bag','animal_count_per_bag','recorded_category_count_per_bag','animal_count_per_gram')
        out[name]={}
        for t in (1,2,3):
            t0=t-1;d=p[:,t0,:];u=v[0,t0];w=z[0,t0]
            tc=[]
            for j in range(3,len(u)):
                if u[j]+w[j]<=0:continue
                tc.append({'taxon_index':j-3,'control_count':float(w[j]),'treated_count':float(u[j]),'change_count':float(u[j]-w[j]),
                    'per_host_load_control':float(w[j]/w[0]),'per_host_load_treated':float(u[j]/u[0])})
            rev=[r for r in tc if r['change_count']<0 and r['per_host_load_treated']>r['per_host_load_control']]
            out[name][str(t)]={'control':dict(zip(metrics,[float(w[0]),float(w[1]),float(w[2]),float(w[1]/w[0])])),
                'treated':dict(zip(metrics,[float(u[0]),float(u[1]),float(u[2]),float(u[1]/u[0])])),
                'ratios':dict(zip(metrics,d[0].tolist())),'bootstrap95':dict(zip(metrics,np.quantile(d[1:],[.025,.975],axis=0).T.tolist())),
                'observed_reversal_count_down_load_up_taxa':len(rev),'observed_taxa':len(tc),'taxon_ledger':tc}
    return out,{str(k):v for k,v in zip(cs,Q)}
def main():
    raw={};meta={}
    for k,i in DOI.items():
        a,h,z=fetch(i);raw[k]=(a,h);meta[k]=z
        print('CIMON_SOURCE '+k+' '+json.dumps(z,ensure_ascii=False),flush=True)
    parsed={};qc={};names={}
    for k,(a,h) in raw.items():parsed[k],qc[k],names[k]=parse(a,h,k)
    rows,jqc=describe(parsed['fauna'],parsed['mass'],parsed['density'])
    cells=pack(rows);out,s=estimate(cells)
    data={'sources':meta,'audit':{'valid':{k:len(v) for k,v in parsed.items()},'qc':qc,'join_qc':jqc,'matched_bags':len(rows),'complete_plots':sum(map(len,cells.values())),'plots_per_cell':{str(k):len(v) for k,v in cells.items()},'taxa':names['fauna']},'effects':out,'cell_support':s,
        'limits':['Cimon, Deslauriers and Cusson 2021 PANGAEA 930967/931117/931119, CC BY4.0, original MEPS 657:93-108 doi:10.3354/meps13546. Original paper and supplement already analyze per-mass and raw abundance; do not claim novel general thinning result. New descriptive endpoint is matched-denominator accounting and taxon-level count/load sign reversals, not new independent study.','Density reduction, enrichment and shade are assigned factors; T1 precedes nutrient and shade application, T2 during, T3 after shade removal. Factor contrasts averaged over other assignments, not independent tests of separate factors. Need provider verification of exact factorial labels and same-bag IDs; same plot-period, sample label and date required. Plant density separately observed on hoop samples, not same bag. Only complete repeated plot histories with positive bag host mass; if exclusions, complete-case selection may change randomized estimand.','Count per mesh bag (nominal diameter about 18cm), not validated per area or total meadow density; animal canopy samples exclude sediment fauna. Count/host gram defined as ratio of mean counts to mean host mass on identical cell support; not mean of individual ratios. Exact arithmetic identity count ratio=mass ratio x load ratio. Category richness includes mixed ranks. Bootstrap within eight assigned cells, resample whole plot histories, conditional on this one experiment; intervals descriptive, no adjustment over factors/times/taxa. No proof of concentration by migration, survival, grazing or predator mechanisms. No main/manuscript changes.']}
    (O/'results.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    print('CIMON_LOAD_JSON '+json.dumps(data,allow_nan=False),flush=True)
if __name__=='__main__':main()
