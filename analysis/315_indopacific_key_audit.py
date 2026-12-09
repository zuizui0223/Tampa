#!/usr/bin/env python3
"""315: response-blind key audit of paired plant and BRUV source. No fish or plant outcomes exported."""
import collections as C,importlib.util,json
from pathlib import Path
sp=importlib.util.spec_from_file_location('indo314',Path(__file__).with_name('314_indopacific_fish_habitat.py'))
m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('indopacific_key_audit');O.mkdir(exist_ok=True)
def main():
    ph,p,pm=m.get(m.DOIS['plant']);fh,f,fm=m.get(m.DOIS['fish'])
    assert pm['sha256']=='c6c8e1a8f7e94883789bf8df75cd19496e25d2ae889262b29aaa5c8b477cf40b'
    assert fm['sha256']=='555735c41e1f997754f691ce515c25b193b1c3d881af7e7ac36bd23a7be9fe8d'
    # Metadata only. Check exactly which documented ID encodes a quadrat and BRUV.
    print('KEY_EXAMPLES '+json.dumps({'plant':[r[:10] for r in p[:10]],'fish':[r[:13] for r in f[:5]]},ensure_ascii=False),flush=True)
    P=C.defaultdict(list);F=C.defaultdict(list)
    for r in p:P[r[0]].append(r)
    for r in f:F[r[0]].append(r)
    common=sorted(P.keys()&F.keys())
    sample=[]
    for country in sorted({r[7] for r in p}):
        c=[e for e in common if P[e][0][7]==country]
        for e in c[:3]:
            sample.append({'plant_keys':[r[:10] for r in P[e][:6]],'fish_keys':[r[:13] for r in F[e][:3]]})
    print('KEY_COMMON_EXAMPLES '+json.dumps(sample,ensure_ascii=False),flush=True)
    out={'plant_rows':len(p),'fish_rows':len(f),'plant_unique_events':len(P),'fish_unique_events':len(F),'shared_events':len(common),
        'plant_rows_per_event':dict(C.Counter(map(len,P.values()))),'fish_rows_per_event':dict(C.Counter(map(len,F.values()))),
        'plant_site_code_unique':len({r[5] for r in p}),'fish_site_code_unique':len({r[10] for r in f}),
        'plant_site_code_overlaps_fish_code':len({r[5] for r in p}&{r[10] for r in f}),
        'plant_site_code_overlaps_fish_country_site':len({r[5] for r in p}&{r[4] for r in f}),
        'plant_quadrat_values':dict(C.Counter(r[6] for r in p)),
        'source_sha256':{'plant':pm['sha256'],'fish':fm['sha256']}}
    (O/'results.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
    print('KEY_JSON '+json.dumps(out,ensure_ascii=False),flush=True)
if __name__=='__main__':main()
