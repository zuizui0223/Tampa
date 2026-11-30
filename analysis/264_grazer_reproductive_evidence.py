#!/usr/bin/env python3
"""Actual fish-access × nutrient × clipping trial and turtle evidence coverage.
Raw source pinned; no reproductive claims from vegetative data."""
import collections as C,csv,io,hashlib,itertools,json,math,sys,zipfile
from pathlib import Path
import numpy as np,openpyxl
ARCH='17c37e4550e129e9eef685499ef68a764b84e52400f381df57bdd3e517be3fcb'
HASH={'turtle_meta.xlsx':'19e2bcba6fc548418156c6cbe428827b5059ab263d6f391e9712c38f1393991e','smulders_Datafile_Fish grazing_ invasive seagrass.xlsx':'62fc53b9837debb125a2d88a62d5787d7c924854a2f96cc6b562a11e4d356abe','smulders_Metadata.csv':'c2c600b94aa90985896c423c11e05c562d9ac8913bc1b50e9cbd1caf79dfff13','smulders_README.txt':'189bb6a2bbadfc8f326c21acf014f90b28eeee22d1f513f962f8b4158b2420bb'}
def load(p):
    b=Path(p).read_bytes();assert hashlib.sha256(b).hexdigest()==ARCH
    out={}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        for n,h in HASH.items():
            k=[k for k in z.namelist() if Path(k).name==n];assert len(k)==1,(n,k)
            raw=z.read(k[0]);assert hashlib.sha256(raw).hexdigest()==h
            out[n]=openpyxl.load_workbook(io.BytesIO(raw),read_only=True,data_only=True) if n.endswith('.xlsx') else raw.decode('utf-8-sig',errors='strict')
    return out
def rows(s):
    a=[list(v) for v in s.values if any(x is not None for x in v)];h=[str(x).strip() if x is not None else f'_empty{i}' for i,x in enumerate(a[0])]
    assert len(h)==len(set(h))
    return [dict(zip(h,v)) for v in a[1:]]
def txt(x):return str(x).strip() if x is not None else ''
def num(x):
    try:y=float(x);return y if math.isfinite(y) else None
    except (ValueError,TypeError):return None
def grp(a,k):
    d=C.defaultdict(list)
    for x in a:d[k(x)].append(x)
    return d
def mean(x):return float(np.mean(x)) if len(x) else None
def counts(x):return dict(C.Counter(map(str,x)))
def meta(w):
    a=rows(w['Data']);assert len(a)==598 and len({r['Unique.ID'] for r in a})==598
    meta_rows=rows(w['Metadata'])
    # Reference title, not possibly inconsistent abbreviated names.
    ref=lambda x:txt(x['Reference'])
    cat=lambda x:txt(x['Response.Cat'])
    v=lambda x:txt(x['Response.Var'])
    f=['Response.Mean_Grazed','Response.Mean_Ungrazed','Response.SD_Grazed','Response.SD_Ungrazed','Response.N_Grazed','Response.N_Ungrazed']
    allcats=grp(a,cat)
    valid=[];qc=C.Counter()
    for r in a:
        g,u,gs,us,gn,un=[num(r[k]) for k in f]
        if g is None or u is None:qc['mean_missing']+=1;continue
        if min(g,u)<=0:qc['mean_nonpositive']+=1;continue
        if None in (gs,us,gn,un) or min(gs,us)<0 or min(gn,un)<2:qc['invalid_uncertainty_or_n']+=1;continue
        L=math.log(u/g);V=gs**2/(gn*g*g)+us**2/(un*u*u)
        valid.append(r|{'LRR':L,'sampling_variance':V})
    rep=[r for r in a if cat(r)=='Reproductive Fitness']
    fields=['Unique.ID','Reference','Reference2','Study.Location','Group','Focal.Species','Focal.Type','Experiment.Duration','Initiation.Month','Finish.Month','Grazing.Type','Response.Cat','Response.Var','Response.Units',*f,'Comments']
    rr=[{k:txt(r[k]) for k in fields} for r in rep]
    # Group is author-coded contrast; no assumption of comparable cohort unless metadata supports it.
    keys=['Reference','Study.Location','Group','Focal.Species','Grazing.Type','Experiment.Duration','Initiation.Month','Finish.Month']
    kf=lambda r:tuple(txt(r[k]) for k in keys)
    by=grp(a,kf)
    matched=[]
    for k in sorted({kf(r) for r in rep}):
        z=by[k]
        matched.append({'key':k,'response_categories':counts(cat(r) for r in z),'other_labels':[v(r) for r in z if cat(r)!='Reproductive Fitness']})
    return {'source_rows':len(a),'source_references':len({ref(r) for r in a}),'numeric_positive_mean_valid_uncertainty_rows':len(valid),'valid_reference_n':len({ref(r) for r in valid}),'qc':dict(qc),'category_coverage':{k:{'rows':len(z),'references':len({ref(r) for r in z}),'valid':sum(cat(r)==k for r in valid),'variables':counts(v(r) for r in z)} for k,z in sorted(allcats.items())},'reproductive_rows':rr,'reproductive_reference_n':len({ref(r) for r in rep}),'valid_reproductive_rows':[{k:txt(r[k]) for k in fields}|{'LRR':r['LRR'],'sampling_variance':r['sampling_variance']} for r in valid if cat(r)=='Reproductive Fitness'],'candidate_same_context_groups':matched,'group_metadata':[r for r in meta_rows if 'group' in txt(r.get('Column.Name')).lower()]}
def trial(w,metadata):
    raw=rows(w['Exp_bare_patch']);assert len(raw)==180
    by=grp(raw,lambda x:(txt(x['Location']),txt(x['Plot'])))
    # Plot IDs may be repeated across treatments; inspect before using any panel.
    ambiguous=[{'key':k,'treatments':sorted({(txt(x['Structure']),txt(x['Clip']),txt(x['Nutrients'])) for x in v})} for k,v in by.items() if len({(txt(x['Structure']),txt(x['Clip']),txt(x['Nutrients'])) for x in v})>1]
    key=lambda x:tuple(txt(x[k]) for k in ('Location','Structure','Clip','Nutrients','Plot'))
    b=grp(raw,key)
    qc=C.Counter();ledger=[]
    for k,v in sorted(b.items()):
        times=grp(v,lambda x:num(x['t#']))
        if set(times)!={0.,1.,2.} or any(len(z)!=1 for z in times.values()):
            qc['not_complete_unique_0_1_2']+=1;continue
        a,c,d=[times[i][0] for i in (0.,1.,2.)]
        t=[num(r['Numdays']) for r in (a,c,d)];s=[num(r['Shoots_Hs']) for r in (a,c,d)]
        if None in t+s or not (t[0]==0<t[1]<t[2] and s[0]==0 and min(s)>=0 and all(x.is_integer() for x in s)):
            qc['invalid_days_or_shoots']+=1;continue
        bm=[num(d[f]) for f in ('Biomass','Biomass_m2','Biomass_m2_d')]
        if None in bm or min(bm)<0:qc['missing_or_invalid_end_biomass']+=1;continue
        mass,areal,rate=bm
        if abs(areal/t[2]-rate)>max(.0001,abs(rate)*.005):qc['biomass_rate_disagreement']+=1;continue
        ledger.append({'location':k[0],'structure':k[1],'clip':k[2],'nutrient':k[3],'plot':k[4],'days':t,'shoots':s,'final_mass':mass,'areal_mass':areal,'rate':rate,'final_count_per_day':s[2]/t[2],'early_count_per_day':s[1]/t[1],'late_net_count_per_day':(s[2]-s[1])/(t[2]-t[1]),'mass_per_recorded_shoot':mass/s[2] if s[2]>0 else None})
    cells=grp(ledger,lambda r:(r['location'],r['structure'],r['clip'],r['nutrient']))
    fields=['rate','final_count_per_day','early_count_per_day','late_net_count_per_day','mass_per_recorded_shoot']
    def summ(z):
        return {'n':len(z),'days':sorted({x['days'][-1] for x in z}),**{f:mean([x[f] for x in z if x[f] is not None]) for f in fields},'zero_final_shoots':sum(x['shoots'][-1]==0 for x in z)}
    output={str(k):summ(z) for k,z in sorted(cells.items())}
    # Within each site and clipping stratum compare N response open vs exclosure.
    # Contrast difference in means on source rate and count scales, no cross-island causal comparison.
    rng=np.random.default_rng(20261201)
    contrasts={}
    for loc in sorted({k[0] for k in cells}):
        structs=sorted({k[1] for k in cells if k[0]==loc})
        clips=sorted({k[2] for k in cells if k[0]==loc})
        for clip in clips:
            for st in structs:
                n=cells.get((loc,st,clip,'NP'),[]);c=cells.get((loc,st,clip,'ambient'),[])
                if min(len(n),len(c))<3:continue
                out={}
                for f in fields:
                    x=np.array([r[f] for r in n if r[f] is not None]);y=np.array([r[f] for r in c if r[f] is not None])
                    if min(len(x),len(y))<3:continue
                    diff=x[rng.integers(len(x),size=(20000,len(x)))].mean(1)-y[rng.integers(len(y),size=(20000,len(y)))].mean(1)
                    out[f]={'NP':float(x.mean()),'ambient':float(y.mean()),'delta':float(x.mean()-y.mean()),'conditional_ci95':np.quantile(diff,[.025,.975]).tolist()}
                contrasts[str((loc,st,clip))]=out
    interactions={}
    # Generic difference-in-differences, only full factorial with two structure levels.
    for loc in sorted({k[0] for k in cells}):
        structs=sorted({k[1] for k in cells if k[0]==loc})
        if len(structs)!=2 or 'Open' not in structs:continue
        cage=next(s for s in structs if s!='Open')
        for clip in sorted({k[2] for k in cells if k[0]==loc}):
            keys=[(loc,s,clip,n) for s in ('Open',cage) for n in ('NP','ambient')]
            if any(len(cells.get(k,[]))<3 for k in keys):continue
            out={}
            for f in fields:
                vs=[np.array([r[f] for r in cells[k] if r[f] is not None]) for k in keys]
                if min(map(len,vs))<3:continue
                m=[v.mean() for v in vs];p=[v[rng.integers(len(v),size=(20000,len(v)))].mean(1) for v in vs]
                out[f]={'open_N_effect':float(m[0]-m[1]),'cage_N_effect':float(m[2]-m[3]),'open_minus_cage_interaction':float(m[0]-m[1]-m[2]+m[3]),'conditional_ci95':np.quantile(p[0]-p[1]-p[2]+p[3],[.025,.975]).tolist()}
            interactions[str((loc,clip,cage))]=out
    # Leaf chemistry: report actual treatment cell values only, not mediation.
    cn=rows(w['CN_leaf']);chem=[]
    for r in cn:
        a=num(r['Perc_N']);c=num(r['Perc_C']);n=num(r['CN'])
        if None in (a,c,n) or min(a,c,n)<=0:continue
        chem.append({k:txt(r[k]) for k in ('Location','Timestep','Species','Clip','Nutrients','Structure','Plot')}|{'N':a,'C':c,'CN':n})
    chem_summary={str(k):{'n':len(v),'mean_N':mean([x['N'] for x in v]),'mean_CN':mean([x['CN'] for x in v])} for k,v in sorted(grp(chem,lambda x:tuple(x[k] for k in ('Location','Timestep','Species','Clip','Nutrients','Structure'))).items())}
    return {'source_rows':len(raw),'complete_plot_keys':len(ledger),'plot_label_ambiguous_across_treatments':ambiguous,'qc':dict(qc),'cell_summaries':output,'nutrient_simple_effects':contrasts,'structure_nutrient_interactions':interactions,'chemistry':chem_summary,'metadata_bare_patch':[x for x in metadata.splitlines() if 'Biomass' in x or 'Exp_bare_patch' in x or 'Shoots_Hs' in x][:40],'plot_ledger':ledger,'limits':['One invasive species in two island experiments, only Bonaire has open/cage comparison. Original paper already reports nutrient-stimulated fish grazing and reduced clonal expansion. Here separate final dry biomass rate and shoot counts over fixed complete plot support; no measured seed production, no actual per capita clonal birth rate or mortality.','Within-cell plot bootstrap conditional on observed plots; allocation/blocking unknown in public workbook, intervals not design-exact or multiplicity-adjusted. Fish access also differs from caging artifacts; no proof of actual mediated nutrient consumption.','Count per day is net shoot stock increment, not production. Mass per recorded shoot conditional on positive count; not individual size measurement. Chemistry from separate samples, not linked individual mediation.','Turtle workbook assembled by previous meta-analysis authors, not new systematic search. Reproductive counts and candidate matching only; no effect pooling or assumed covariance.']}
def main():
    d=load(sys.argv[1]);a=meta(d['turtle_meta.xlsx']);b=trial(d['smulders_Datafile_Fish grazing_ invasive seagrass.xlsx'],d['smulders_Metadata.csv'])
    out={'source_archive':ARCH,'source_sha256':HASH,'turtle_meta_audit':a,'fish_trial':b}
    Path(sys.argv[2]).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    compact={'turtle_meta_audit':a,'fish_trial':{k:v for k,v in b.items() if k!='plot_ledger'},'source_archive':ARCH}
    print('GRAZER_RESULT '+json.dumps(compact,allow_nan=False))
if __name__=='__main__':main()
