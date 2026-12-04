#!/usr/bin/env python3
"""296: joint signed species-response omnibus and design calibration.
Proposed before any verified 295 outcome. Simulation is not ecological evidence.
Original 295 endpoint and multiplicity family remain unchanged.
"""
import argparse,importlib.util,itertools,json
from pathlib import Path
import numpy as np
O=Path('species_environment_omnibus')
def omnibus(parts, block_ids, seed=296):
    # parts: pair -> (y, nuisance Z, standardized exposure E, row calendar block)
    ids=sorted(set(block_ids)); B=len(ids)
    if B<6: return {'status':'insufficient_calendar_blocks'}
    if B<=12: S=np.array(list(itertools.product((-1.,1.),repeat=B)))
    else: S=np.random.default_rng(seed).choice([-1.,1.],size=(3999,B))
    obs=[]; draw=[]; labels=[]
    for pair,(y,Z,E,block) in parts.items():
        X=np.column_stack([Z,E]); inv=np.linalg.pinv(X)
        f=Z@np.linalg.pinv(Z)@y; r=y-f
        b=(inv@y)[-E.shape[1]:]
        signs=S[:,np.searchsorted(ids,block)]
        d=(r[None,:]*signs)@inv[-E.shape[1]:].T
        obs.extend(b.tolist());draw.append(d);labels.extend([pair+':'+str(j) for j in range(E.shape[1])])
    draw=np.column_stack(draw); obs=np.array(obs)
    sd=np.sqrt(np.mean(draw**2,axis=0)); use=sd>1e-12
    if not np.all(use):return {'status':'degenerate_null_scale'}
    score=np.abs(obs/sd); ref=np.max(np.abs(draw/sd),axis=1); T=float(score.max())
    return {'status':'estimated','blocks':B,'draws':len(S),'max_score':T,'p_global':float((1+np.sum(ref>=T-1e-12))/(len(ref)+1)),'scores':dict(zip(labels,score.tolist())),'coefficients':dict(zip(labels,obs.tolist())),'global_null_max_adjusted_p':dict(zip(labels,[(1+int((ref>=x-1e-12).sum()))/(len(ref)+1) for x in score]))}
def simulate():
    rng=np.random.default_rng(296)
    rows=[]
    # Synthetic designs only: 4 bays, 3 years/block. One species has
    # effect on exposure0, others do not. Pair contrasts share taxa.
    for B in (6,8,9):
      for effect in (0.,.25,.5):
        p=[]
        for _ in range(240):
          years=np.tile(np.arange(3*B),4);bay=np.repeat(np.arange(4),3*B);block=years//3; N=len(years)
          Z=np.column_stack([np.ones(N),np.eye(4)[bay,1:],(years-years.mean())/years.std()])
          E=rng.normal(size=(N,3))+.45*rng.normal(size=(B,3))[block]; E=(E-E.mean(0))/E.std(0)
          Y=rng.normal(size=(N,3))+.65*rng.normal(size=(B,3))[block]+.25*rng.normal(size=(4,3))[bay]
          Y[:,0]+=effect*E[:,0]
          parts={f'{a}-{b}':(Y[:,a]-Y[:,b],Z,E,block) for a,b in [(0,1),(0,2),(1,2)]}
          q=omnibus(parts,block);assert q['status']=='estimated';p.append(q['p_global'])
        rows.append(dict(blocks=B,effect=effect,replicates=len(p),reject_05=float(np.mean(np.array(p)<=.05)),median_p=float(np.median(p))))
    return rows
def empirical():
    spec=importlib.util.spec_from_file_location('m295',Path(__file__).with_name('295_species_environment_response.py'))
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    tr,a=m.source();an,b=m.monthly()
    out={}
    specs={'main':(.10,45,6,()),'freq5':(.05,45,6,()),'exact':(0.,45,6,()),'season90':(.10,90,6,()),'window3':(.10,45,3,()),'exclude2016_17':(.10,45,6,(2016,2017))}
    for lab,args in specs.items():
        d=m.matched(tr,an,*args);parts={};aud={}
        for x,y in itertools.combinations(m.TAXA,2):
            key=x+'-'+y;z=d[d.pair==key] if len(d) else d
            audit=m.fit(z,'signed',permutation=False);aud[key]=audit
            if audit.get('status')!='estimated':continue
            counts=z.groupby('bay')['year'].nunique()
            z=z[z.bay.isin(counts[counts>=5].index)]
            q=m.matrix(z);f,Z,E,sd=q
            block=(f.year.to_numpy(int)-1998)//3
            aud[key]['calendar_blocks']=int(len(np.unique(block)))
            if len(np.unique(block))<6:continue
            parts[key]=(f.signed.to_numpy(float),Z,E,block)
        # All planned pairs must pass; no post-outcome removal to rescue fit.
        z={'status':'insufficient_complete_family'} if len(parts)!=3 else omnibus(parts,np.concatenate([v[3] for v in parts.values()]))
        out[lab]={'matched_rows':len(d),'pair_support':aud,'result':z}
    return {'audit':{'seagrass':a,'water_quality':b},'panels':out,'exposure_order':m.ENV}
def main():
    p=argparse.ArgumentParser();p.add_argument('--simulate',action='store_true');args=p.parse_args()
    O.mkdir(exist_ok=True)
    if args.simulate:
        z={'simulation_only':True,'seed':296,'replicates_per_cell':240,'results':simulate()}
        path=O/'simulation.json'
    else:
        z=empirical();path=O/'empirical.json'
    z['limits']=['Supplement to 295 planned before any verified outcome. Signed change only: gain minus loss is signed change, so gross directional endpoints remain secondary in 295. Max standardized coefficient statistic under global null across all three exposures and three pairs. Joint calendar-block signs shared across all pair regressions. Controls fit under full environmental null; scale each coefficient by root mean square of its conditional reference draws. Reference is approximate conditional regression diagnostic, not an exact population test. Individual max-adjusted scores are global-null diagnostics, not strong familywise inference under partial alternatives.','Simulation uses arbitrary dimensionless Gaussian outcomes, one species exposure effect 0/.25/.5, within-species calendar-block correlation and bay offsets. All four bays present, no missing pairs, simplified controls. Actual incomplete data and residual confounding may be harder. 240 repeats/cell, simulation precision limited. No physical environmental effect or seagrass result inferred.','Actual test requires all 3 pair fits, each with original 295 support and >=6 calendar blocks. Same source, candidate gates and covariates. Bay-year exposure, no direct causal claim. Sensitivities overlap, original 295 remains separate. No main/TNC/manuscript changes.']
    path.write_text(json.dumps(z,indent=2,allow_nan=False)+'\n')
    print('STRESS_OMNIBUS_JSON '+json.dumps(z,allow_nan=False),flush=True)
if __name__=='__main__':main()
