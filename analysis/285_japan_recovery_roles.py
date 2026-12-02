#!/usr/bin/env python3
"""Independent half-quadrat classification and outcome: observed post-decline
frequency changes, returning taxa vs other taxa, and externally coded strategy.
No verified physical disturbance, individual survival, or seed recruitment claim.
"""
import collections as C, hashlib, importlib.util, itertools, json, math
from pathlib import Path
import numpy as np
sp=importlib.util.spec_from_file_location('m283',Path(__file__).with_name('283_japan_compensation_nulls.py'));m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('japan_recovery_roles');O.mkdir(exist_ok=True)
# Collier et al. 2021 Fig. 2, doi:10.1016/j.ecolind.2020.107156
EXACT={'Halophila ovalis':0,'Halodule uninervis':.5,'Cymodocea rotundata':1,'Cymodocea serrulata':1,'Syringodium isoetifolium':1,'Thalassia hemprichii':2,'Enhalus acoroides':2}
# Broader genus-level sensitivity, IUCN Explaining Ocean Warming 2016 Fig. 3.5.1;
# not a species/population measurement. Ruppia included in provider panel.
GENUS={'Halophila':0,'Ruppia':0,'Halodule':.5,'Zostera':.5,'Syringodium':1,'Cymodocea':1,'Phyllospadix':1.5,'Thalassia':2,'Enhalus':2}
def avg(v):return float(np.mean(v)) if len(v) else None
def key(a):return (a['site'],a['station'],a['year'])
def triples(v,exact):
    p,_=m.pairs(v,exact);lookup={key(a):b for a,b in p}
    return [(a,b,lookup[key(b)]) for a,b in p if key(b) in lookup]
def halves(v,seed,flip):
    h={}
    for a in v:
        k=key(a)
        # No use of composition or response to choose sample subsets.
        s=int.from_bytes(hashlib.sha256((str(seed)+'|'+repr(k)).encode()).digest()[:8],'little')
        perm=np.random.default_rng(s).permutation(20)
        if flip:perm=np.r_[perm[10:],perm[:10]]
        h[k]=(a['x'][perm[:10]],a['x'][perm[10:]])
    return h
def event_ledger(tr,h,names,threshold):
    out=[]
    for a,b,c in tr:
        A,B=[np.array([h[key(z)][i] for z in (a,b,c)]) for i in (0,1)]
        # A: define history; B: separate response and baseline.
        occ=(A.sum(2)>0).mean(1)
        change=float(occ[1]-occ[0])
        kind='decline' if occ[0]>=.3-1e-9 and change<=-threshold+1e-9 else 'stable' if abs(change)<=.1+1e-9 else 'other'
        pa=A.mean(1);pb=B.mean(1);d=pb[2]-pb[1]
        # Only taxa explicitly recorded before classification time are called prior detected.
        prior=pa[0]>=.2-1e-9
        prior_any=pa[0]>0
        lost=(pa[0]-pa[1]>=.2-1e-9)&prior
        gp=np.maximum(d,0)
        # True species origin cannot be inferred: this is frequency accounting.
        r={'site':a['site'],'region':m.reg(a['site']),'station':a['station'],'year':b['year'],'kind':kind,
           'class_occ':occ.tolist(),'outcome_occ':(B.sum(2)>0).mean(1).tolist(),'n_taxa':len(a['panel']),
           'total_gain':float(gp.sum()),'prior_detected_gain':float(gp[prior_any].sum()),'prior_declining_gain':float(gp[lost].sum()),
           'prior_nondetected_gain':float(gp[~prior_any].sum()),'any_gain':bool(gp.sum()>1e-9),'sp':[]}
        for i,t in enumerate(a['panel']):
            name=names[t]
            r['sp'].append({'taxon':name,'pre_a':float(pa[0,i]),'mid_a':float(pa[1,i]),'mid_b':float(pb[1,i]),'post_b':float(pb[2,i]),'delta_b':float(d[i]),'prior_detected':bool(prior_any[i]),'prior_declining':bool(lost[i]),'exact_trait':EXACT.get(name),'genus_trait':GENUS.get(name.split()[0])})
        out.append(r)
    return out
def weighted(rows,value):
    g=C.defaultdict(lambda:C.defaultdict(list))
    for r in rows:g[r['region']][(r['site'],r['station'])].append(value(r))
    z={k:{'stations':len(st),'events':sum(len(v) for v in st.values()),'mean':avg([avg(v) for v in st.values()])} for k,st in sorted(g.items())}
    return {'regions':z,'equal_region_mean':avg([v['mean'] for v in z.values()]),'n_regions':len(z),'n_events':len(rows),'n_stations':sum(v['stations'] for v in z.values())}
def accounting(rows,kind):
    z=[r for r in rows if r['kind']==kind];pos=[r for r in z if r['any_gain']]
    gp=sum(r['total_gain'] for r in z)
    return {'events':len(z),'stations':len({(r['site'],r['station']) for r in z}),'regions':len({r['region'] for r in z}),'with_positive_gain':len(pos),'gross_gain':gp,
      'prior_detected_share':sum(r['prior_detected_gain'] for r in z)/gp if gp else None,
      'prior_declining_share':sum(r['prior_declining_gain'] for r in z)/gp if gp else None,
      'prior_nondetected_share':sum(r['prior_nondetected_gain'] for r in z)/gp if gp else None,
      'mean_outcome_occupancy_change':weighted(z,lambda r:r['outcome_occ'][2]-r['outcome_occ'][1]),
      'mean_share_among_gain_events':weighted(pos,lambda r:r['prior_detected_gain']/r['total_gain']),
      'per_region':{k:{'events':len(v),'gross_gain':sum(r['total_gain'] for r in v),'prior_declining_gain':sum(r['prior_declining_gain'] for r in v),'prior_detected_gain':sum(r['prior_detected_gain'] for r in v)} for k in sorted({r['region'] for r in z}) for v in [[r for r in z if r['region']==k]]}}
def within_event(rows,trait,kind,prior=True):
    # Matched same-station-year taxa with exact current frequency (10 quadrats),
    # both detected pre-year in classifier half. No lookahead eligibility.
    # Pair mean is reduced to one event before equal station/region summaries.
    zz=[];support=C.Counter()
    for r in rows:
        if r['kind']!=kind:continue
        sp=[s for s in r['sp'] if s[trait] is not None and (s['prior_detected'] if prior else (s['pre_a']>0 or s['mid_a']>0))]
        pairs=[]
        for a,b in itertools.combinations(sp,2):
            if abs(a['mid_b']-b['mid_b'])>1e-9 or abs(a[trait]-b[trait])<1e-9:continue
            if a[trait]>b[trait]:a,b=b,a
            pairs.append((a['delta_b']-b['delta_b'])/(b[trait]-a[trait]))
            support[a['taxon']+' | '+b['taxon']]+=1
        if pairs:zz.append(r|{'slope_fast_minus_slow':avg(pairs),'taxon_pairs':len(pairs)})
    return weighted(zz,lambda r:r['slope_fast_minus_slow'])|{'pair_comparisons':sum(r['taxon_pairs'] for r in zz),'taxon_pair_support':dict(support)}
def history_matched(rows):
    # Same taxon/station, exact independent current frequency, prior detection
    # and <=5 years apart. Contrast community decline vs stable, no outcome used
    # for matching. This is history-conditioned association, not causal.
    group=C.defaultdict(lambda:{'decline':[],'stable':[]})
    for r in rows:
        if r['kind'] not in ('decline','stable'):continue
        for s in r['sp']:
            if not (s['pre_a']>0 or s['mid_a']>0):continue
            k=(r['site'],r['station'],s['taxon'],round(s['mid_b']*10),s['prior_detected'])
            group[k][r['kind']].append((r,s))
    zz=[]
    for k,v in sorted(group.items()):
        cand=[]
        for i,(r,s) in enumerate(v['decline']):
            for j,(q,t) in enumerate(v['stable']):
                gap=abs(r['year']-q['year'])
                # nonoverlapping three-year windows; prevent reuse of a visit in a pair.
                if 3<=gap<=5:cand.append((gap,r['year'],q['year'],i,j))
        aa=set();bb=set()
        for gap,y,z,i,j in sorted(cand):
            if i in aa or j in bb:continue
            aa.add(i);bb.add(j)
            r,s=v['decline'][i];q,t=v['stable'][j]
            zz.append(r|{'taxon':s['taxon'],'difference':s['delta_b']-t['delta_b'],'decline_delta':s['delta_b'],'stable_delta':t['delta_b']})
    # Avoid weighting events with many matched taxa disproportionately.
    ev=C.defaultdict(list)
    for r in zz:ev[(r['site'],r['station'],r['year'])].append(r)
    e=[v[0]|{'difference':avg([r['difference'] for r in v])} for v in ev.values()]
    return weighted(e,lambda r:r['difference'])|{'matched_taxon_contrasts':len(zz),'species_counts':dict(C.Counter(r['taxon'] for r in zz))}
def run(v,names):
    out={}
    for exact in (False,True):
        tr=triples(v,exact);label='exact' if exact else 'primary'
        out[label]={'triples':len(tr),'splits':{}}
        for seed in (20261202,20261203,20261204,20261205):
            for flip in (False,True):
                h=halves(v,seed,flip);r=event_ledger(tr,h,names,.2)
                out[label]['splits'][str(seed)+('-swap' if flip else '')]={'accounting':{k:accounting(r,k) for k in ('decline','stable')},
                    'trait':{t:{k:within_event(r,t,k) for k in ('decline','stable')} for t in ('exact_trait','genus_trait')},
                    'history_matched':history_matched(r)}
    return out
def selftest():
    # A/B split flips exactly, and partition counts retained.
    x={'site':'a','station':1,'year':2000,'x':np.arange(40).reshape(20,2)}
    h=halves([x],1,False)[key(x)];j=halves([x],1,True)[key(x)]
    assert np.array_equal(h[0],j[1]) and np.array_equal(h[1],j[0])
if __name__=='__main__':
    selftest();a,q,names=m.m.load();v=m.m.visits(a,q);assert len(v)==640
    r=run(v,names)
    out={'source_sha256':m.m.HASH,'trait_exact':EXACT,'trait_genus_sensitivity':GENUS,'panels':r,'limits':['Three contiguous annual visits, same taxon panel and prior position/season/depth eligibility. Classifier uses random half-quadrats A in first two years, outcome uses B in middle and final year; split halves are not necessarily independent under spatial autocorrelation. Decline means >=20pp lower observed union frequency in A, not verified external disturbance. Stable controls <=10pp absolute change in A; B outcome never used for classification.','Gross positive changes are changes in recorded species frequency, not recruitment, survival, biomass, causal compensation or evidence that one taxon physically replaced another. Prior not detected may reflect rare resident or sampling. No inference of seeds vs clones.','Matched trait contrast conditions on exact B current frequency and prior A detection; compares faster vs slower strategy within event, then equal station and region; species-level classification primary, genus-level mapping sensitivity, no phylogenetic or habitat correction. Eight overlapping splits and exact subset are sensitivity, not independent experiments. Sparse support may block inference. History contrast matches same taxon and station across nonoverlapping three-year windows; greedy outcome-blind, no causal interpretation. No conventional p-values, regional summary conditional on monitored regions.']}
    (O/'results.json').write_text(json.dumps(out,indent=2,ensure_ascii=False,allow_nan=False)+'\n')
    summary={}
    for label,p in r.items():
        s=p['splits'];primary=s['20261202']
        summary[label]={'triples':p['triples'],'primary_split':primary,'split_sensitivity':{k:{'decline_events':z['accounting']['decline']['events'],'decline_with_gain':z['accounting']['decline']['with_positive_gain'],'prior_detected_share':z['accounting']['decline']['prior_detected_share'],'prior_declining_share':z['accounting']['decline']['prior_declining_share'],'recovery_union_change':z['accounting']['decline']['mean_outcome_occupancy_change']['equal_region_mean'],'exact_trait_decline':z['trait']['exact_trait']['decline']['equal_region_mean'],'exact_trait_events':z['trait']['exact_trait']['decline']['n_events'],'genus_trait_decline':z['trait']['genus_trait']['decline']['equal_region_mean'],'genus_trait_events':z['trait']['genus_trait']['decline']['n_events'],'history_contrast':z['history_matched']['equal_region_mean'],'history_events':z['history_matched']['n_events']} for k,z in s.items()}}
    print('RECOVERY_ROLES_JSON '+json.dumps({'source_sha256':out['source_sha256'],'panels':summary,'limits':out['limits']},ensure_ascii=False,allow_nan=False),flush=True)
