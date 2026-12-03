#!/usr/bin/env python3
"""293: co-sampled life-history contrasts in continuous annual frequency changes.
Exact virtual anchor subsampling, independent remainder for change estimate under
iid sampling; sampling-only conditional reference and binomial moment diagnostic.
No observed external disturbance; do not call realized change resistance/recovery.
"""
import collections as C,functools,importlib.util,itertools,json,math
from pathlib import Path
import numpy as np
from scipy.stats import hypergeom
sp=importlib.util.spec_from_file_location('m291',Path(__file__).with_name('291_cross_region_low_frequency.py'));m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('continuous_life_history');O.mkdir(exist_ok=True)
# Species-level source classifications: Collier et al 2021 Fig 2,
# doi:10.1016/j.ecolind.2020.107156; Florida restoration paper
# doi:10.1038/s41598-019-51856-9 (pioneer, intermediate, climax).
JP={'Halophila ovalis':0,'Halodule uninervis':.5,'Cymodocea rotundata':1,'Cymodocea serrulata':1,'Syringodium isoetifolium':1,'Thalassia hemprichii':2,'Enhalus acoroides':2}
TB={'Halodule wrightii':0,'Syringodium filiforme':1,'Thalassia testudinum':2}
# Species-specific ranks only; no genus extrapolation to Zostera, Ruppia, etc.
@functools.lru_cache(maxsize=100000)
def null_amp(n,m,tot):
    lo=max(0,tot-m);hi=min(n,tot);x=np.arange(lo,hi+1)
    p=hypergeom.pmf(x,n+m,tot,n)
    assert abs(p.sum()-1)<1e-9
    d=(tot-x)/m-x/n
    return float(p@np.maximum(d,0)),float(p@np.maximum(-d,0))
@functools.lru_cache(maxsize=100000)
def source(n,c,k):
    a=np.arange(k+1);p=hypergeom.pmf(a,n,c,k)
    assert abs(p.sum()-1)<1e-9
    return p
def features(n,c,m,d,k):
    # Source anchor count a, remainder frequency u, target frequency v.
    # E[(v-u)^2 - v(1-v)/(m-1) - u(1-u)/(n-k-1)] = latent change^2
    # under independent binomial placements at the two surveys.
    prob=source(n,c,k);a=np.arange(k+1);v=d/m
    u=(c-a)/(n-k);z=v-u
    raw=np.zeros((k+1,7))
    for i in range(k+1):
        if prob[i]==0:continue
        nn=null_amp(n-k,m,c-i+d)
        gain=max(z[i],0);loss=max(-z[i],0)
        raw[i]=[u[i],gain,loss,gain-nn[0],loss-nn[1],z[i]**2-u[i]*(1-u[i])/(n-k-1)-v*(1-v)/(m-1),z[i]]
    return prob,raw
NAMES=['held_source_frequency','positive_increment','negative_increment_magnitude','positive_increment_minus_sampling_reference','negative_increment_minus_sampling_reference','noise_corrected_squared_increment','signed_increment']
def station_rows(seg,traits,k,include_zero=False):
    rows=[]
    for s in seg:
        n=s['n'];c=s['counts'];tax=s['taxa']
        for i in range(len(n)-1):
            n0,n1=int(n[i]),int(n[i+1])
            if n0<k+3 or n1<3:continue
            ff={j:features(n0,int(c[i,j]),n1,int(c[i+1,j]),k) for j,t in enumerate(tax) if t in traits}
            for a,b in itertools.combinations(ff,2):
                if traits[tax[a]]==traits[tax[b]]:continue
                if traits[tax[a]]>traits[tax[b]]:a,b=b,a
                pa,fa=ff[a];pb,fb=ff[b];w=pa*pb
                # Independent virtual anchors for the two taxa, matched on exact count.
                # Nonzero interior anchor states primary, zero allowed in sensitivity.
                w[-1]=0
                if not include_zero:w[0]=0
                mass=float(w.sum())
                if mass<.05:continue
                f=w@fa/mass;g=w@fb/mass
                rows.append({'region':s['region'],'station':str(s['station']),'year':int(s['years'][i+1]),
                  'pair':tax[a]+' | '+tax[b],'distance':traits[tax[b]]-traits[tax[a]],'mass':mass,
                  'fast':f,'slow':g,'diff':f-g})
    return rows
def summaries(rows):
    if not rows:return {'status':'no_support'}
    g=C.defaultdict(lambda:C.defaultdict(lambda:C.defaultdict(list)))
    for r in rows:g[r['region']][r['station']][r['year']].append(r)
    # Equal species-pair weights within station-year, then year, station, region.
    def vec(z):
        v=np.array([np.r_[r['fast'],r['slow'],r['diff']] for r in z]);w=np.array([r['mass'] for r in z]);return np.average(v,axis=0,weights=w)
    st={r:{s:np.mean([vec(z) for z in y.values()],axis=0) for s,y in ss.items()} for r,ss in g.items()}
    reg={r:np.mean(list(z.values()),axis=0) for r,z in st.items()}
    a=np.mean(list(reg.values()),axis=0);n=len(NAMES)
    def dic(x):return {k:float(v) for k,v in zip(NAMES,x)}
    # Block bootstrap stations within each observed region. Conditional on
    # region sample and observed years, no inference to new regions/years.
    rng=np.random.default_rng(293);boot=[]
    for r,z in st.items():
        x=np.array(list(z.values()));ix=rng.integers(len(x),size=(3999,len(x)))
        boot.append(x[ix].mean(1))
    boot=np.mean(boot,axis=0)[:,2*n:]
    # Asymmetry difference: extra positive changes minus extra negative changes.
    # This is algebraically signed net increment; report, not a separate mechanism.
    # Amplitude sum, after sampling-only reference, is the more direct volatility comparison.
    amplitude=float(a[2*n+3]+a[2*n+4]);ab=boot[:,3]+boot[:,4]
    rr={r:{'stations':len(st[r]),'fast_minus_slow':dic(x[2*n:]),'sampling_adjusted_amplitude_difference':float(x[2*n+3]+x[2*n+4])} for r,x in reg.items()}
    return {'pair_year_rows':len(rows),'stations':sum(len(z) for z in st.values()),'regions':len(st),'station_years':sum(len(y) for ss in g.values() for y in ss.values()),
      'effective_anchor_overlap_mass':sum(r['mass'] for r in rows),'pair_support':dict(C.Counter(r['pair'] for r in rows)),
      'fast':dic(a[:n]),'slow':dic(a[n:2*n]),'fast_minus_slow':dic(a[2*n:]),
      'conditional_station_bootstrap95':{k:[float(l),float(h)] for k,l,h in zip(NAMES,*np.quantile(boot,[.025,.975],axis=0))},
      'sampling_adjusted_amplitude_difference':amplitude,'conditional_amplitude_bootstrap95':np.quantile(ab,[.025,.975]).tolist(),
      'by_region':rr,'leave_region_out_amplitude':{r:float(np.mean([x[2*n+3]+x[2*n+4] for k,x in reg.items() if k!=r])) for r in reg if len(reg)>1}}
def run(seg,traits,k,zero):
    z=station_rows(seg,traits,k,zero)
    return {'all':summaries(z),'pair_specific':{p:summaries([r for r in z if r['pair']==p]) for p in sorted({r['pair'] for r in z})},
            'distance_ge1':summaries([r for r in z if r['distance']>=1])}
def selftest():
    p,f=features(20,10,20,10,5);assert abs(p.sum()-1)<1e-9
    for a,b in [(5,4),(10,10)]:
        g,l=null_amp(a,b,4);assert abs(g-l)<1e-10
    # No sampling error at constant 0 or 1.
    p,f=features(20,0,20,0,5);assert np.allclose(f[0],0)
def main():
    selftest();jj,ja=m.japan();tm,ta=m.tampa();out={}
    for name,sets,traits in [('Japan',{'primary':jj['primary'],'exact':jj['exact']},JP),('Tampa',{'primary':tm(10,45),'season90':tm(10,90)},TB)]:
        out[name]={}
        for label,seg in sets.items():
            for k,zero in [(5,False),(5,True),(10,False)]:
                out[name][label+'_k'+str(k)+('_incl0' if zero else '')]=run(seg,traits,k,zero)
    data={'source_audit':{'Japan':ja,'Tampa':ta},'trait_codes':{'Japan':JP,'Tampa':TB},'panels':out,'limits':['Positive/negative increments are observed changes in frequency of sampled points, not physiological growth rate, mortality, or post-disturbance recovery. No external disturbance classification. Directly classified species only; rank is ordinal, not quantitative growth rate. Co-sampled comparisons share site and year, but species-specific microhabitat and baseline latent abundance can differ.','Condition on exact equal source anchor counts, exclude zero and saturated anchors primary; independent virtual subsampling of taxa. Change measured from remaining source points to full next survey. Under independent binomial points, anchor and remainder samples independent before conditioning on full observed counts; actual spatial autocorrelation/fixed meter marks can violate this. Held remainder frequency difference reported as balance diagnostic.','Sampling-only reference uses hypergeometric allocation of pooled remaining-source and target successes conditional on no change/exchangeable samples. Subtract expected positive and negative change magnitudes, not estimates of true gain or loss. Noise-corrected squared increment relies on independent binomial points/years; negative values possible. Pair support and region bootstrap conditional on observed regions, years and species. Species-pair and annual contrasts dependent; no global causal trait inference.','Same contiguous source panels as 291; 5-point anchor primary, 10 and zero-inclusive sensitivities, exact Japan and relaxed Tampa season. Source pool and environmental drivers not modeled. No protected manuscript changes.']}
    (O/'results.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    # Keep regional support and selected pair-specific summaries in log without nested bootstrap arrays.
    summary={d:{k:{'all':v['all'],'distance_ge1':v['distance_ge1'],'pair_specific':{p:{x:y for x,y in z.items() if x in ('pair_year_rows','stations','regions','fast_minus_slow','sampling_adjusted_amplitude_difference','conditional_amplitude_bootstrap95')} for p,z in v['pair_specific'].items()}} for k,v in ps.items()} for d,ps in out.items()}
    print('LIFE_DYNAMICS_JSON '+json.dumps(data|{'panels':summary},allow_nan=False),flush=True)
if __name__=='__main__':main()
