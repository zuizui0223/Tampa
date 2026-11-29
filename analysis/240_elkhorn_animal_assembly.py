#!/usr/bin/env python3
"""Taxon-specific animal recovery in Elkhorn eelgrass; exact trap arrays, no inferred consumption."""
import collections as C,datetime as dt,hashlib,io,itertools,json,math,re,sys,zipfile
from pathlib import Path
import openpyxl
import numpy as np
ARCH='cc4b4dca24a430f87704284a7840df39724878f555355f483da8b5724307cc8d'
FILES={'Macrofaunal_Diversity_Data_withReadMe.xlsx':'2ecf73abd78d23a3dbf046b59d90753d2b34fca58f088741c90f51129434a378','Dryad_EelgrassMonitoring_11052020.xlsx':'fea91d54dd727412bff1fe4fcd1c32c4de680da92bbfc06d65a7657d2078f2e7'}
HABS=['Reference','2015 Restoration','2016 Restoration','Unvegetated']
GEARS=['minnow trap','shrimp pot']
# Exact source labels, no family-level inference of seed predation.
# Holbrook et al. 2000 studied these two crabs consuming Phyllospadix fruits/seedling-attached seeds,
# not local Z. marina. Pugettia productus is a source spelling, retain separate and exclude sensitivity.
SURF={'Pugettia producta','Pugettia productus','Pachygrapsus crassipes'}
DIRECT={'Carcinus maenas'}
# Source article identifies Cancridae as potential predators of mesograzers, not direct seed consumers.
CANCRID_GENERA={'Cancer','Metacarcinus','Romaleon','Glebocarcinus'}
def sha(b):return hashlib.sha256(b).hexdigest()
def load(path):
    raw=Path(path).read_bytes();assert sha(raw)==ARCH
    out={}
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        for n,h in FILES.items():
            b=z.read(next(k for k in z.namelist() if Path(k).name==n));assert sha(b)==h
            out[n]=openpyxl.load_workbook(io.BytesIO(b),data_only=True,read_only=True)
    return out
def rows(s):
    a=list(s.values);h=a[0];assert len(set(h))==len(h)
    return [dict(zip(h,r)) for r in a[1:] if any(x is not None for x in r)]
def date(v):
    if isinstance(v,(dt.datetime,dt.date)):return v.date() if isinstance(v,dt.datetime) else v
    return dt.datetime.strptime(str(v),'%m/%d/%Y').date()
def mean(v):return float(np.mean(v)) if len(v) else None
def q(v):return list(map(float,np.quantile(v,[.25,.5,.75]))) if len(v) else None
def build(w):
    a=rows(w['Macrofaunal_Diversity_Data_withReadMe.xlsx']['All Data'])
    assert len(a)==5480
    d=C.defaultdict(lambda:C.defaultdict(list));tot=C.Counter();audit=C.Counter();size=C.defaultdict(list)
    raw_categories=C.Counter((str(x['strata']).strip(),str(x['habitat']).strip(),str(x['gear_type']).strip().lower(),str(x['fish_invert']).strip().lower()) for x in a)
    print('ELKHORN_CATEGORY_QC '+json.dumps({str(k):v for k,v in raw_categories.items()}))
    for x in a:
        k=(date(x['deployment_date']).isoformat(),str(x['strata']).strip(),str(x['plot']).strip(),str(x['habitat']).strip())
        g=str(x['gear_type']).strip().lower();typ=str(x['fish_invert']).strip().lower();assert g in GEARS and typ in ('fish','invert'),(g,typ)
        assert k[3] in HABS and k[1] in ('A','B','C','D','E'),k
        if k[1] not in ('A','B','C'):audit['outside_reference_strata_rows']+=1;continue
        n=int(x['n']);assert n in (0,1) and float(x['n'])==n
        sp=str(x['Species']).strip();v=x['size_mm']
        if n==0:assert sp in ('0','0.0','None',''),(k,sp)
        else:
            assert sp not in ('0','0.0','None',''),(k,sp);tot[(typ,sp)]+=1
            try:
                v=float(v);assert math.isfinite(v) and v>0
                size[sp].append(v)
            except (TypeError,ValueError,AssertionError):audit['positive_missing_or_invalid_size']+=1
        d[k][(g,typ)].append((n,sp))
    req={(g,t) for g in GEARS for t in ('fish','invert')}
    arr=[];allarr=[]
    for (dte,s,plot,hab),z in sorted(d.items()):
        complete=set(z)==req
        for gt,ls in z.items():
            nn=[x[0] for x in ls]
            if 0 in nn and (len(nn)>1 or sum(nn)>0):audit['mixed_zero_positive_or_duplicate_zero_groups']+=1
        if not complete:audit['incomplete_array']+=1
        row={'date':dte,'year':int(dte[:4]),'month':dte[:7],'strata':s,'plot':plot,'habitat':hab,'complete':complete}
        allarr.append(row)
        if not complete:continue
        cnt=C.Counter();gcnt={g:C.Counter() for g in GEARS}
        fis=inv=0
        for (gear,typ),ls in z.items():
            for n,sp in ls:
                if not n:continue
                cnt[sp]+=n;gcnt[gear][sp]+=n
                if typ=='fish':fis+=n
                else:inv+=n
        surf=sum(cnt[x] for x in SURF);can=sum(v for x,v in cnt.items() if x.split()[0] in CANCRID_GENERA)
        row.update(fish=fis,invert=inv,total=fis+inv,richness=len(cnt),surf_candidate=surf,surf_exact=sum(cnt[x] for x in SURF-{'Pugettia productus'}),green_crab=cnt['Carcinus maenas'],cancrid=can,counts=dict(cnt),gear_counts={g:dict(c) for g,c in gcnt.items()})
        arr.append(row)
    return arr,allarr,{'source_records':len(a),'arrays':len(d),'complete_arrays':len(arr),'qc':dict(audit),'taxa':[{'type':t,'name':s,'n':n,'size_n':len(size[s]),'size_q':q(size[s])} for (t,s),n in sorted(tot.items(),key=lambda k:(k[0][0],-k[1],k[0][1]))]}
def bykey(a,key):
    d=C.defaultdict(list)
    for x in a:d[key(x)].append(x)
    return d
def habitat_summary(arr):
    out={}
    for hab,rs in sorted(bykey(arr,lambda x:x['habitat']).items()):
        out[hab]={'arrays':len(rs),'plots':len({x['plot'] for x in rs}),'dates':len({x['date'] for x in rs}),'counts':{k:sum(x[k] for x in rs) for k in ('fish','invert','total','surf_candidate','surf_exact','green_crab','cancrid')},'taxon_cpue':dict(C.Counter({s:sum(x['counts'].get(s,0) for x in rs)/len(rs) for s in {s for x in rs for s in x['counts']}}))}
    return out
def match(arr):
    # Compare only habitat means from same date and stratum; average within date then across strata, equal weight.
    cc=bykey(arr,lambda x:(x['strata'],x['date']))
    fields=['fish','invert','total','richness','surf_candidate','surf_exact','green_crab','cancrid']
    taxa=sorted({k for x in arr for k in x['counts']})
    def compare(h1,h0):
        r=[]
        for (s,d),a in sorted(cc.items()):
            h=bykey(a,lambda x:x['habitat'])
            if h1 not in h or h0 not in h:continue
            v,z=h[h1],h[h0]
            m={k:[mean([x[k] for x in v]),mean([x[k] for x in z])] for k in fields}
            tm={k:[mean([x['counts'].get(k,0) for x in v]),mean([x['counts'].get(k,0) for x in z])] for k in taxa}
            r.append({'strata':s,'date':d,'year':int(d[:4]),'n':[len(v),len(z)],'means':m,'taxa':tm})
        def avg(rr,k,sub='means'):
            if not rr:return None
            vv=bykey(rr,lambda x:x['strata'])
            a=np.array([np.mean([z[sub][k] for z in v],axis=0) for v in vv.values()])
            return {'A':float(a[:,0].mean()),'B':float(a[:,1].mean()),'difference':float((a[:,0]-a[:,1]).mean()),'strata':len(a),'strata_differences':{s:mean([z[sub][k][0]-z[sub][k][1] for z in v]) for s,v in vv.items()}}
        return {'A':h1,'B':h0,'matched_strata_dates':len(r),'strata':len({x['strata'] for x in r}),'metrics':{k:avg(r,k) for k in fields},'by_year':{str(y):{'matched':len(rs),'metrics':{k:avg(rs,k) for k in fields}} for y,rs in sorted(bykey(r,lambda x:x['year']).items())},'taxa':{k:avg(r,k,'taxa') for k in taxa},'ledger':r}
    return {a+'__'+b:compare(a,b) for a,b in [('2015 Restoration','Unvegetated'),('2016 Restoration','Unvegetated'),('2015 Restoration','Reference'),('2016 Restoration','Reference'),('Reference','Unvegetated')]}
def plants(w,arr):
    a=rows(w['Dryad_EelgrassMonitoring_11052020.xlsx']['Sheet1']);assert len(a)==276
    audit=C.Counter();data=C.defaultdict(list)
    for x in a:
        id=str(x['strata_num']).strip();t=str(x['type']).strip();st=str(x['strata']).strip();dte=date(x['month']).isoformat()[:7]
        if t not in ('2015','2016'):audit['nonrestoration_rows']+=1;continue
        if not re.fullmatch(r'[A-E]\d+',id) or id[0]!=st:audit['unmatched_plot_code']+=1;continue
        try:
            shoot=float(x['shoot_count']);flower=float(x['#_flowering']);assert math.isfinite(shoot) and math.isfinite(flower) and 0<=flower<=shoot
        except (TypeError,ValueError,AssertionError):audit['invalid_or_missing_flower_shoot']+=1;continue
        data[(id,t+' Restoration',dte)].append((shoot,flower))
    # Exact identifiers only, no nearby or date-nearest substitutions.
    join=[]
    for x in arr:
        if x['habitat'] not in HABS[1:3]:continue
        ma=re.fullmatch(r'([ABC])_(\d+)_(201[56] Restoration)',x['plot'])
        if not ma or ma[1]!=x['strata'] or ma[3]!=x['habitat']:audit['unparseable_animal_plot']+=1;continue
        key=(ma[1]+ma[2],ma[3],x['month'])
        if key not in data:audit['no_same_month_plot_record']+=1;continue
        v=data[key]
        if len(set(v))!=1:audit['conflicting_plant_month']+=1;continue
        sh,fl=v[0]
        if sh<=0:audit['zero_plant_shoot']+=1;continue
        join.append({k:x[k] for k in ('date','strata','plot','habitat','fish','invert','surf_candidate','surf_exact','green_crab','cancrid')}|{'plant_id':key[0],'shoot':sh,'flower':fl,'flower_fraction':fl/sh})
    # Summaries only. Plant and animal quadrats are not identical; same key may indicate adjacent sample, not proven contact.
    per=bykey(join,lambda x:x['flower']>0)
    return {'plant_records':len(a),'eligible_plant_keys':len(data),'exact_id_month_rows':len(join),'exact_distinct_plot_months':len({(x['plant_id'],x['habitat'],x['date'][:7]) for x in join}),'qc':dict(audit),'flower_positive_summary':{str(k):{'n':len(v),'mean_surf_candidates':mean([x['surf_candidate'] for x in v]),'mean_green_crab':mean([x['green_crab'] for x in v]),'mean_cancrid':mean([x['cancrid'] for x in v])} for k,v in per.items()},'ledger':join}
def main():
    w=load(sys.argv[1]);arr,allarr,audit=build(w)
    out={'archive':ARCH,'source_files':FILES,'audit':audit,'habitats':habitat_summary(arr),'matched':match(arr),'plants':plants(w,arr),'limits':['Source trap arrays contain one minnow trap and one shrimp pot; complete gear-by-fish/invertebrate reporting required; zeros only explicit records, absent taxa within a complete array treated as not captured, not absent in habitat. Individual records may share plot/date. Equal stratum means from matched stratum-date comparisons; no independent-site CI, no causal restoration or sea otter effect.','Pugettia productus source spelling retained as provisional candidate label, sensitivity excludes it. Holbrook et al. 2000 tested Pugettia producta and Pachygrapsus crassipes on surfgrass Phyllospadix, not local Zostera. Only exact Carcinus maenas has separate eelgrass seed predation evidence. No rate transfer or ranking all crabs by function. Cancridae proxy by source genus, not known seed predators.','Plant and animal tables linked only at exact normalized plot label, restoration cohort and calendar month; no verified exact sampling location within plot or day. Not actual consumption, pollination, seed fate or causal effect.','Original paper already reports macrofaunal community recovery and mesograzer/predator contrasts. New focus is candidate predator taxon-specific trajectory during matched restoration/unvegetated/reference sampling, not discovery of faunal recovery.']}
    Path(sys.argv[2]).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    compact={**out,'matched':{k:{j:x for j,x in v.items() if j!='ledger'} for k,v in out['matched'].items()},'plants':{k:v for k,v in out['plants'].items() if k!='ledger'}}
    print('ELKHORN_ANALYSIS '+json.dumps(compact,allow_nan=False))
if __name__=='__main__':main()
