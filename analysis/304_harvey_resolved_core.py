#!/usr/bin/env python3
"""304: resolve structurally missing Unknown field without imputing counts.
Response-open support repair following 303 zero matched cores.
"""
import collections as C,importlib.util,json,math
from pathlib import Path
import numpy as np
sp=importlib.util.spec_from_file_location('m303',Path(__file__).with_name('303_harvey_core_structure.py'));m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('harvey_resolved_core');O.mkdir(exist_ok=True)
def clean(a,h):
    taxa=[k for k in h[h.index('Amphipoda'):h.index('Total')] if k!='Unknown']
    assert len(taxa)==58
    qc=C.Counter();g=C.defaultdict(list);ar=C.Counter()
    for r in a:
        s=m.site(r['Site']);d=m.date(r['Date_Collected']);rep=r['Replicate'].strip().upper()
        if s is None or d is None or d.year not in (2017,2018):qc['bad_key_or_year']+=1;continue
        if rep not in ('Q1','Q2','E1','E2','I1','I2'):qc['nonstandard_rep']+=1;continue
        if m.num(r['Core_size'])!=176.6:qc['not_176_6']+=1;continue
        if r['Subsample'].strip().upper()!='N':qc['not_explicit_full_count']+=1;continue
        c=[m.num(r[k]) for k in taxa];n=m.num(r['Total']);u=m.num(r['Unknown'])
        if n is None or n!=round(n) or any(x is None or x!=round(x) for x in c):qc['incomplete_known_taxa_or_total']+=1;continue
        # No Unknown imputation. Only resolved counts, not richness including
        # missing unknown. Reconcile exactly against independent total;
        # if numeric Unknown exists, require it matches the residual.
        resolved=sum(c);gap=n-resolved
        if gap<0 or (u is not None and abs(gap-u)>1e-8) or (u is None and abs(gap)>1e-8):qc['total_inconsistent_with_resolved_counts']+=1;continue
        if u is not None and u>0:qc['explicit_unknown_positive']+=1
        ar[str(r['resource_name'])]+=1
        q={'fauna':float(resolved),'provider_total':n,'rich':sum(x>0 for x in c),'rare5':m.rare(c,5),'rare10':m.rare(c,10),
           'core_size':176.6,'subsample':'N','sample_id':r['Sample_ID'],'lat':float(r['Site_Latitude']) if not m.m.ismiss(r['Site_Latitude']) else None,
           'lon':float(r['Site_Longitude']) if not m.m.ismiss(r['Site_Longitude']) else None}
        g[(s,d.isoformat(),rep)].append(q)
    qc['ambiguous_keys']=sum(len(v)>1 for v in g.values())
    return {k:v[0] for k,v in g.items() if len(v)==1},dict(qc),dict(ar)
def bio(a):
    # Retain independent measured state variables; a missing above-ground
    # weight excludes only models using that endpoint. Never impute.
    g=C.defaultdict(list);qc=C.Counter()
    for r in a:
        s=m.site(r['Site']);d=m.date(r['Date_Collected']);rep=r['Replicate'].strip().upper()
        if s is None or d is None or d.year not in (2017,2018) or rep not in ('Q1','Q2','E1','E2','I1','I2'):qc['bad_key']+=1;continue
        ag,bg,sh=[m.num(r[k]) for k in ('Total_AboveGround_Dry_Biomass','Total_BelowGround_Dry_Biomass','Total_Shoots')]
        if sh is not None and sh!=round(sh):sh=None
        if sh==0 and ag is not None and ag>0:ag=None;qc['positive_ag_zero_shoot']+=1
        if all(x is None for x in (ag,bg,sh)):qc['no_measured_state']+=1;continue
        g[(s,d.isoformat(),rep)].append({'ag':ag,'bg':bg,'shoot':sh,'sample_id':r['Sample_ID']})
    qc['ambiguous_keys']=sum(len(v)>1 for v in g.values())
    return {k:v[0] for k,v in g.items() if len(v)==1},dict(qc)
def paired(rows):
    out=[]
    for (s,d),z in sorted(m.group(rows,lambda r:(r['site'],r['date'])).items()):
        if len(z)!=2 or {r['rep'] for r in z}!={'Q1','Q2'}:continue
        a,b=sorted(z,key=lambda r:r['rep'])
        q={'site':s,'date':d,'both_positive_shoot':all(r['shoot'] is not None and r['shoot']>0 for r in z)}
        for k in ('ag','bg','shoot','fauna','rich','rare5','rare10'):
            q[k]=None if a[k] is None or b[k] is None else math.log1p(b[k])-math.log1p(a[k])
        out.append(q)
    return out
def panel(z):
    return {'pairs':len(z),'sites':len({r['site'] for r in z}),'dates':dict(C.Counter(r['date'][:7] for r in z)),
      'tests':{y:{'+'.join(xs):m.assoc(z,xs,y) for xs in [('ag',),('bg',),('shoot',),('ag','bg'),('shoot','ag'),('shoot','bg')]} for y in ('fauna','rich','rare5','rare10')}}
def main():
    raw=m.load();f,fqc,resources=clean(*raw['infauna']);b,bqc=bio(raw['biomass'][0]);rows=m.match(b,f)
    p=paired(rows);out={}
    for lab,z in [('all',p),('both_positive_shoot',[r for r in p if r['both_positive_shoot']]),('complete_biomass',[r for r in p if all(r[x] is not None for x in ('ag','bg','shoot'))]),('nov2017',[r for r in p if r['date'].startswith('2017-11')])]:
        out[lab]=panel(z)
    # Independent site/year comparison after the hurricane: same Q1,Q2
    # site-date panel, no unverified November 2018 date reconciliation.
    visits=[]
    for (s,d),z in sorted(m.group(rows,lambda r:(r['site'],r['date'])).items()):
        if len(z)!=2 or {r['rep'] for r in z}!={'Q1','Q2'}:continue
        visits.append({'site':s,'date':d,**{k:float(np.mean([r[k] for r in z])) if all(r[k] is not None for r in z) else None for k in ('ag','bg','shoot','fauna','rich')}})
    summary={'source_hashes':{k:v[1] for k,v in m.PIN.items()},'audit':{'fauna_valid':len(f),'fauna_exclusions':fqc,'fauna_resources':resources,'biomass_valid':len(b),'biomass_exclusions':bqc,'matched_cores':len(rows),'matched_sites':len({r['site'] for r in rows}),'matched_dates':dict(C.Counter(r['date'][:7] for r in rows)),'state_complete_counts':{k:sum(r[k] is not None for r in rows) for k in ('ag','bg','shoot')}},'panels':out,'visits':visits,
    'limits':['Support repair after 303, not independent test or response-selected effect. Unknown field omitted from resolved category profile; missing/text Unknown not converted to zero. All 58 resolved count fields complete integer nonnegative and provider Total exactly reconciled with resolved sum plus numeric Unknown when available, otherwise resolved sum alone. Primary full-count non-subsampled 176.6 area cores only.','Use available independently observed biomass variables without imputation; missing AG excludes AG models only; different supports reported. Same date/site/replicate Q1,Q2 composite matching, source IDs differ, plausible not guaranteed identical cores. No pre-event fauna observations, no causality or direct recovery estimate. Exclude year 2019 inconsistent with stated 2017–18 scope; no repair of suspicious November 2018 day values.','Pair contrast and site sign reference as 303; all tested coefficients retained, nominal conditional p exploratory and multiplicity not controlled. Category richness mixed ranks, rarefaction on resolved counts. Physical core and taxonomic protocols need provider confirmation before publication.']}
    (O/'results.json').write_text(json.dumps(summary|{'core_ledger':rows},indent=2,allow_nan=False)+'\n')
    print('HARVEY_RESOLVED_JSON '+json.dumps(summary,allow_nan=False),flush=True)
if __name__=='__main__':main()
