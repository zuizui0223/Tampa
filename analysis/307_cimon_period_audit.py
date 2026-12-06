#!/usr/bin/env python3
"""307: verify all 40 plots period by period rather than select consistent treatment histories."""
import collections as C,importlib.util,itertools,json,re
from pathlib import Path
import numpy as np
s=importlib.util.spec_from_file_location('m306',Path(__file__).with_name('306_cimon_density_load.py'));m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
O=Path('cimon_period_audit');O.mkdir(exist_ok=True)
PIN={'fauna':'1dcb6cdeea700f4b779e630691d852817fad007f80c179354870913523ca0f8e','mass':'f23c12989031dc5551c2cffc26fe481f7f76e0b4de892e363a01be1f8de26ef7','density':'cc86685d5eb78b462c46dee246567de8b82361b4ef9fcb63a76a1a5386f19420'}
def main():
    parsed={};names={}
    for k,i in m.DOI.items():
        a,h,z=m.fetch(i);assert z['sha256']==PIN[k]
        parsed[k],q,names[k]=m.parse(a,h,k);assert not q
    rows,jqc=m.describe(parsed['fauna'],parsed['mass'],parsed['density']);assert len(rows)==120 and not jqc
    def norm(s):
        z=re.fullmatch(r'P0*(\d+)',s.strip().upper());assert z,s
        return 'P'+str(int(z.group(1)))
    def norm_density(s):
        z=re.fullmatch(r'P0*(\d+)(?:-\d+)?',s.strip().upper());return 'P'+str(int(z.group(1))) if z else None
    alias=C.defaultdict(set)
    seen=set()
    for r in rows:
        old=r['plot'];r['plot']=norm(old);alias[r['plot']].add(old)
        key=(r['plot'],r['period']);assert key not in seen,key;seen.add(key)
        # Density source has additional replicate suffixes; do not infer a
        # matching hoop measurement or aggregate it for this bag comparison.
        r['density']=None
    p=C.defaultdict(dict)
    for r in rows:p[r['plot']][r['period']]=r['cell']
    assert len(p)==40 and all(len(v)==3 for v in p.values())
    inconsistent={k:{str(t):c for t,c in v.items()} for k,v in sorted(p.items()) if len(set(v.values()))!=1}
    bset=C.defaultdict(set)
    for k,z in parsed['density'].items():
        if k[1]==0:
            key=norm_density(k[0])
            if key is not None:bset[key].add(z['cell'])
    baseline={k:next(iter(v)) for k,v in bset.items() if len(v)==1}
    baseline_eligible=set(baseline)==set(p) and set(baseline.values())==set(itertools.product((0,1),repeat=3)) and min(C.Counter(baseline.values()).values())>=3
    out={}
    for lab in ('period_recorded','baseline_assignment','stable_history'):
        if lab=='baseline_assignment' and not baseline_eligible:continue
        out[lab]={}
        for t in (1,2,3):
            r=[x for x in rows if x['period']==t and (lab!='stable_history' or x['plot'] not in inconsistent)]
            c=C.defaultdict(list)
            for x in r:
                key=baseline[x['plot']] if lab=='baseline_assignment' else x['cell']
                # Use 306 arithmetic accounting with a single time slice
                # repeated only as computational input, never as replicates.
                c[key].append([x,x,x])
            if len(c)!=8 or min(map(len,c.values()))<3:
                out[lab][str(t)]={'status':'insufficient_cells','n':len(r),'cells':{str(k):len(v) for k,v in c.items()}};continue
            a,q=m.estimate(c)
            out[lab][str(t)]={'n':len(r),'cells':{str(k):len(v) for k,v in c.items()},'effects':{k:v['1'] for k,v in a.items()}}
    data={'source_hashes':PIN,'inconsistent_plot_treatment_labels':inconsistent,'n_plot':len(p),'plot_label_aliases':{k:sorted(v) for k,v in alias.items() if len(v)>1},'baseline_assignment_count':len(baseline),'baseline_eligible':baseline_eligible,'density_T0_labels':sorted(k[0] for k in parsed['density'] if k[1]==0),'baseline_conflicts':{k:sorted(v) for k,v in bset.items() if len(v)>1},
    'density_assignment_disagreements':{str(t):sum(x['cell']!=baseline[x['plot']] for x in rows if x['period']==t and x['plot'] in baseline) for t in (1,2,3)},
    'panels':out,'taxa':names['fauna'],'limits':['306 restricted to 31 exact-string plot histories; 307 normalizes P0-prefixed numeric labels only after verifying one-to-one plot-period identity, then audits assignments. Main period-recorded 40 bags per sampling period, separate cell bootstrap; baseline T0 assignment sensitivity conditional on Plot IDs meaning the same physical plots. Any remaining treatment-label contradictions require provider confirmation; do not claim strict randomized intention-to-treat result if they remain. Stable-history comparison is selected support.','T1 precedes nutrient/shade manipulation; contrast by assigned future nutrient/shade at T1 is baseline imbalance, not intervention. Counts per bag and ratio of mean counts to mean host mass, not total site abundance. Factor marginal contrasts average remaining assignments; bootstrap within cells, no across-time inference or multiplicity control. Original paper already compares raw/per-mass endpoints. Taxon-level sign reversals descriptive.']}
    (O/'results.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    compact={lab:{t:{**b,'effects':{k:{x:y for x,y in z.items() if x!='taxon_ledger' or lab=='period_recorded'} for k,z in b.get('effects',{}).items()}} for t,b in v.items()} for lab,v in out.items()}
    print('CIMON_PERIOD_JSON '+json.dumps(data|{'panels':compact},allow_nan=False),flush=True)
if __name__=='__main__':main()
