#!/usr/bin/env python3
"""303: Harvey seagrass quantitative state and infauna on compatible core labels.
Frozen source hashes, exact date/replicate matching, no pre-storm animal inference.
"""
import collections as C,csv,datetime as D,hashlib,importlib.util,itertools,json,math,re
from pathlib import Path
import numpy as np
sp=importlib.util.spec_from_file_location('m302',Path(__file__).with_name('302_harvey_source_audit.py'));m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('harvey_core_structure');O.mkdir(exist_ok=True)
PIN={
'cover':('https://datadocs.bco-dmo.org/dataset/813480/file/qAAoqMKfzKGRmV/seagrass_pct_cover.csv','5f8df9c35923122cdaf5445bc08be3e1bbd0f3856df7c6dfc843d60f8b13ecaf',128),
'biomass':('https://datadocs.bco-dmo.org/file/EKKyE6YFk3Xm4n/biomass.csv','753c0c092b1a8d1a6f507dff6d75ccedd3be1c487976f1fce84bec705eed06f4',225),
'infauna':('https://datadocs.bco-dmo.org/dataset/816622/file/xooyA96FB79XGk/infauna_concat.csv','6938483a8cafe240d16b22b66a266a7ccb735639175a863d0b51dd814f91711d',182),
'nekton':('https://datadocs.bco-dmo.org/dataset/813563/file/zqqADxWfR3wgMG/nekton.csv','4c01b74742d2463f4f130ff8d4d533cf1187ae874803e00b622475a5ec76c769',160),
'squidpop':('https://datadocs.bco-dmo.org/dataset/815393/file/933joO6UYEjrw5/squidpop.csv','845d64a3cf143b51f2dd3a8c5d3bda23b424c777bbdc40f9c3eaec17ac3ba318',72)}
def load():
    out={}
    for k,(u,h,n) in PIN.items():
        b,_,_=m.fetch(u);assert hashlib.sha256(b).hexdigest()==h,(k,'drift')
        a,f=m.parse(b);assert len(a)==n
        out[k]=(a,f)
    return out
def num(v):
    try:
        x=float(v)
        return x if math.isfinite(x) and x>=0 else None
    except (TypeError,ValueError):return None
def site(s):
    z=re.fullmatch(r'(NERR|CCBAY|CCB)\s*0*(\d+)',s.strip().upper())
    if not z:return None
    a,b=z.groups();return ('CCB' if a=='CCBAY' else a)+str(int(b))
def date(s):
    try:return D.date.fromisoformat(s)
    except (ValueError,TypeError):return None
def group(a,key):
    d=C.defaultdict(list)
    for x in a:d[key(x)].append(x)
    return d
def rare(c,k):
    # Observed category richness at a fixed number of recorded individuals.
    n=int(sum(c))
    if n<k:return None
    den=math.comb(n,k)
    return float(sum(1-(math.comb(n-int(x),k)/den if n-int(x)>=k else 0.) for x in c if x>0))
def clean_bio(a):
    g=C.defaultdict(list);qc=C.Counter()
    for r in a:
        s=site(r['Site']);d=date(r['Date_Collected']);rep=r['Replicate'].strip().upper()
        if s is None or d is None or d.year not in (2017,2018) or d<D.date(2017,8,26):qc['invalid_or_outside_date_site']+=1;continue
        if rep not in ('Q1','Q2','E1','E2','I1','I2'):qc['nonstandard_rep']+=1;continue
        ag,bg,sh,ep=[num(r[k]) for k in ('Total_AboveGround_Dry_Biomass','Total_BelowGround_Dry_Biomass','Total_Shoots','Total_Epiphyte_Dry_Biomass')]
        if any(x is None for x in (ag,bg,sh)):qc['missing_primary_state']+=1;continue
        if sh!=round(sh):qc['noninteger_shoot_count']+=1;continue
        if sh==0 and ag>0:qc['positive_ag_zero_shoot']+=1;continue
        g[(s,d.isoformat(),rep)].append({'ag':ag,'bg':bg,'shoot':sh,'epiphyte':ep,'sample_id':r['Sample_ID']})
    qc['ambiguous_keys']=sum(len(v)>1 for v in g.values())
    return {k:v[0] for k,v in g.items() if len(v)==1},dict(qc)
def clean_fauna(a,h):
    # All count fields between the first taxon and Total are provider
    # categories, not taxonomic species richness. Extrapolated subsamples
    # excluded for main comparison; preserve explicit zeros only.
    taxa=h[h.index('Amphipoda'):h.index('Total')]
    assert len(taxa)>30
    g=C.defaultdict(list);qc=C.Counter();core_counts=C.Counter()
    for r in a:
        s=site(r['Site']);d=date(r['Date_Collected']);rep=r['Replicate'].strip().upper()
        if s is None or d is None or d.year not in (2017,2018) or d<D.date(2017,8,26):qc['invalid_or_outside_date_site']+=1;continue
        if rep not in ('Q1','Q2','E1','E2','I1','I2'):qc['nonstandard_rep']+=1;continue
        area=num(r['Core_size'])
        if area not in (176.6,63.6):qc['unknown_area']+=1;continue
        c=[num(r[k]) for k in taxa];total=num(r['Total'])
        if any(x is None or x!=round(x) for x in c) or total is None:qc['missing_or_noninteger_counts']+=1;continue
        if abs(total-sum(c))>1e-8:qc['count_total_disagrees']+=1;continue
        sub=r['Subsample'].strip().upper()
        if sub not in ('N','Y'):qc['missing_subsample_flag']+=1;continue
        core_counts[str(area)+'_'+sub]+=1
        q={'fauna':total,'rich':sum(x>0 for x in c),'rare5':rare(c,5),'rare10':rare(c,10),'core_size':area,'subsample':sub,
           'location':r['Core_location'],'resource_name':r['resource_name'],'sample_id':r['Sample_ID'],
           'lat':float(r['Site_Latitude']) if not m.ismiss(r['Site_Latitude']) else None,
           'lon':float(r['Site_Longitude']) if not m.ismiss(r['Site_Longitude']) else None}
        g[(s,d.isoformat(),rep)].append(q)
    qc['ambiguous_keys']=sum(len(v)>1 for v in g.values())
    return {k:v[0] for k,v in g.items() if len(v)==1},dict(qc),dict(core_counts),taxa
def match(b,f):
    out=[]
    for k in sorted(set(b)&set(f)):
        z=f[k];x=b[k]
        if k[2] not in ('Q1','Q2') or z['core_size']!=176.6 or z['subsample']!='N':continue
        out.append({'site':k[0],'date':k[1],'rep':k[2],**{a:v for a,v in x.items() if a!='sample_id'},**{a:v for a,v in z.items() if a!='sample_id'},
          'biomass_ID':x['sample_id'],'infauna_ID':z['sample_id']})
    return out
def paired(rows):
    # Q1/Q2 only, same site and date; use relative changes in log1p.
    out=[]
    for (s,d),z in sorted(group(rows,lambda r:(r['site'],r['date'])).items()):
        if len(z)!=2 or {r['rep'] for r in z}!={'Q1','Q2'}:continue
        a,b=sorted(z,key=lambda r:r['rep'])
        q={'site':s,'date':d,'both_positive_shoot':min(a['shoot'],b['shoot'])>0}
        for k in ('ag','bg','shoot','fauna','rich','rare5','rare10'):
            q[k]=None if a[k] is None or b[k] is None else math.log1p(b[k])-math.log1p(a[k])
        out.append(q)
    return out
def assoc(rows,xs,y):
    z=[r for r in rows if r[y] is not None and all(r[k] is not None for k in xs)]
    s=sorted({r['site'] for r in z})
    a={'pairs':len(z),'sites':len(s)}
    if len(z)<10 or len(s)<5:return a|{'status':'insufficient_support'}
    X=np.array([[r[k] for k in xs] for r in z]);Y=np.array([r[y] for r in z]);w=np.array([1/sum(r['site']==t['site'] for t in z) for r in z])
    def calc(ii):
        A=X[ii];v=Y[ii];ww=w[ii]
        if len(A)<len(xs)+4 or np.linalg.matrix_rank(A)<len(xs):return None
        return (np.linalg.pinv(A*np.sqrt(ww[:,None]))@(v*np.sqrt(ww))).tolist()
    b=calc(np.ones(len(z),bool))
    if b is None:return a|{'status':'insufficient_rank'}
    ids=np.array([s.index(r['site']) for r in z])
    # Joint sign reversal of fauna Q2-Q1 at each site, preserving dependence
    # across dates; conditional reference assumes exchangeability of two cores.
    if len(s)<=12:signs=np.array(list(itertools.product((-1.,1.),repeat=len(s))))
    else:signs=np.random.default_rng(303).choice([-1.,1.],size=(3999,len(s)))
    inv=np.linalg.pinv(X*np.sqrt(w[:,None]));dr=(signs[:,ids]*Y[None,:]*np.sqrt(w)[None,:])@inv.T
    return a|{'status':'estimated','coefficients':dict(zip(xs,b)),'conditional_p_two_sided':dict(zip(xs,((1+(np.abs(dr)>=np.abs(b)[None,:]-1e-12).sum(0))/(len(dr)+1)).tolist())),
      'leave_site_out':{k:dict(zip(xs,v)) for k in s if (v:=calc(ids!=s.index(k))) is not None},
      'reference_draws':len(dr)}
def cover(a):
    # Source date may be missing in 2017 September, month and year present.
    # Verify 16 unique sites with 8 recorded years/visits and use actual
    # source year/month without inventing day. Not BACI.
    g=C.defaultdict(list);qc=C.Counter()
    for r in a:
        s=site(r['Site_ID'])
        try:y=int(r['Year']);mo=int(r['Month']);y=y+2000 if y<100 else y
        except ValueError:qc['bad_year_month']+=1;continue
        dt=date(r['ISO_Date_Local'])
        if dt and (dt.year!=y or dt.month!=mo):qc['date_inconsistent']+=1;continue
        c=[num(r[k]) for k in ('PCovAllGrass','PCovHalodule','PCovThalassia','PCovSyringodium','PCovHalophila','PCovRuppia','PCovBare')]
        if s is None or any(v is None or v>100 for v in c):qc['bad_cover']+=1;continue
        if abs(c[0]+c[-1]-100)>.5:qc['union_bare_disagreement']+=1;continue
        g[s].append({'year':y,'month':mo,'cover':c[0],'species':c[1:-1],'lat':float(r['Latitude']),'lon':float(r['Longitude'])})
    out=[]
    for s,z in sorted(g.items()):
        a=[r for r in z if r['year']==2017 and r['month'] in (7,8)]
        b=[r for r in z if r['year']==2017 and r['month']==9]
        c=[r for r in z if r['year']==2018 and r['month']==9]
        if not len(a)==len(b)==len(c)==1:continue
        a,b,c=a[0],b[0],c[0]
        out.append({'site':s,'pre':a['cover'],'post':b['cover'],'year_after':c['cover'],
            'pre_species':a['species'],'post_species':b['species'],'year_after_species':c['species'],
            'lat':a['lat'],'lon':a['lon']})
    return out,dict(qc)
def post_site_link(cv,matched):
    # Early post-event paired cores only, November 2017. No animal baseline.
    # Site-name and independent coordinates required, no nearest-site matching.
    rows=[]
    q=group([r for r in matched if r['date'].startswith('2017-11')],lambda r:r['site'])
    for r in cv:
        z=q.get(r['site'],[])
        if len(z)<2 or len({v['date'] for v in z})!=1 or {v['rep'] for v in z}!={'Q1','Q2'}:continue
        if any(v['lat'] is None or v['lon'] is None for v in z):continue
        dist=max(111320*math.hypot(r['lat']-v['lat'],(r['lon']-v['lon'])*math.cos(math.radians(r['lat']))) for v in z)
        if dist>100:continue
        rows.append({'site':r['site'],'coordinate_distance_m':dist,'pre_cover':r['pre'],'post_cover':r['post'],'cover_change':r['post']-r['pre'],
             **{k:float(np.mean([v[k] for v in z])) for k in ('ag','bg','shoot','fauna','rich')}})
    return rows
def main():
    assert rare([2,3],1)==1 and rare([2,3],5)==2
    raw=load();b,bqc=clean_bio(raw['biomass'][0]);f,fqc,areas,taxa=clean_fauna(*raw['infauna'])
    rows=match(b,f);p=paired(rows);cv,cqc=cover(raw['cover'][0])
    panels={}
    for lab,z in [('all',p),('both_positive_shoot',[r for r in p if r['both_positive_shoot']]),('nov2017',[r for r in p if r['date'].startswith('2017-11')])]:
        panels[lab]={'pairs':len(z),'sites':len({r['site'] for r in z}),'tests':{y:{'+'.join(xs):assoc(z,xs,y) for xs in [('ag',),('bg',),('shoot',),('ag','bg'),('shoot','ag')]} for y in ('fauna','rich','rare5','rare10')}}
    # Simultaneous monthly biomass and infauna core cohort; no inference
    # based on fuzzy times or edge/interior codes with unknown core footprint.
    link=post_site_link(cv,rows)
    out={'source_hashes':{k:v[1] for k,v in PIN.items()},'audit':{'biomass_unique':len(b),'biomass_exclusions':bqc,'infauna_unique':len(f),'infauna_exclusions':fqc,'infauna_area_subsample':areas,
        'exact_composite_key_intersection_before_area_filter':len(set(b)&set(f)),'matched_Q_176_6_not_subsampled':len(rows),'matched_site_dates':len({(r['site'],r['date']) for r in rows}),
        'matched_sites':len({r['site'] for r in rows}),'matched_months':dict(C.Counter(r['date'][:7] for r in rows)),'cover_exclusions':cqc,'fauna_category_count':len(taxa)},
        'paired_panels':panels,'cover_2017_before_after_2018':cv,'early_post_site_crosswalk':link,'core_ledger':rows,
        'limits':['Exploratory source-specific analysis after hurricane; original vegetation impact already published. No pre-event animal core record; no inference of animal recovery or causal hurricane impact. Compatible same canonical site/date/Q1 or Q2, 176.6 cm2 infauna core and no subsampling, only unique composite keys, no nearest-time merge. Site name normalization removes leading zero and spaces, and CCBAY prefix only for cover with coordinate check; not definitive physical core barcode linkage because Sample_ID strings differ.','Biomass in original dry-mass units and shoot counts, no unverified area conversion; compare log1p Q2-Q1 at same site-date. Taxonomic category count not species richness, mixed ranks. Require all counts recorded and sum matches source Total. No missingness imputation. Rarefaction conditions on observed total, subset changes.','Equal site-weight regression through zero within-site-date contrasts, joint site-level sign flips conditional on exchangeability and independent site blocks (unverified). Not independent dates, no causal plant effects; multiple exploratory outcomes, no familywide claim. Joint ag/bg and shoot/ag separate diagnostics.','Cover site-year records use month if date missing, no invented day; observed pre/post 2017 and September 2018 not BACI, no historical seasonal control. Early animal link descriptive ledger, requires both Q cores and coordinates <=100 m. Squidpop and nekton downloaded but not fitted; do not interpret PA or gear without source protocol.']}
    (O/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('HARVEY_CORE_JSON '+json.dumps({k:v for k,v in out.items() if k!='core_ledger'},allow_nan=False),flush=True)
if __name__=='__main__':main()
