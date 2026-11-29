#!/usr/bin/env python3
"""Sexual partner availability conditional on mapped clone architecture.
Sex/flowering are unobserved; exact scenario expectation, not fertilization prediction.
"""
import hashlib, importlib.util, io, json, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.sparse import csr_matrix
p=Path(__file__).with_name('177_enhalus_virtual_removal_geometry.py')
s=importlib.util.spec_from_file_location('geom',p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
RADII=[1.,2.,4.,8.]
PS=[.25,.5,.75];QS=[.1,.3,1.]
N_SHUFFLE=399
def profile(adj,g):
    n=len(g);ng=int(g.max())+1
    H=csr_matrix((np.ones(n,dtype=np.int16),(np.arange(n),g)),shape=(n,ng))
    cnt=(adj@H).toarray().astype(int)
    alln=cnt.sum(axis=1);own=cnt[np.arange(n),g].copy()
    cnt[np.arange(n),g]=0
    return cnt,alln,own
def scenario(cnt,alln,own,p,q):
    # Conditional focal genet female, other genet sexes iid Bernoulli(p).
    # Male ramets independently flowering Bernoulli(q) within a male genet.
    # Synchronized sensitivity: one shared flowering Bernoulli(q) for the whole genet.
    # All sampled focal ramets treated as potential recipients; no donor beyond radius/plot.
    independent=(1-p*q)**alln
    exclude=(1-p*q)**(alln-own)
    actual=np.prod(1-p*(1-(1-q)**cnt),axis=1)
    synchron=(1-p*q)**(cnt>0).sum(axis=1)
    assert np.all(independent<=exclude+1e-12) and np.all(exclude<=actual+1e-12) and np.all(actual<=synchron+1e-12)
    return np.array([independent,exclude,actual,synchron])
def summaries(x,g):
    w=1/np.bincount(g)[g];w/=w.sum()
    return {'ramet_mean':x.mean(axis=1).tolist(),'genet_equal_mean':(x@w).tolist()}
def getplot(xy,g):
    d=cdist(xy,xy);ng=len(np.unique(g));n=len(g)
    out={}
    rng=np.random.default_rng(20261129)
    # Shared shuffled clone assignments across radii. Preserve exact MLG multiplicities and sampled coordinates.
    gs=[rng.permutation(g) for _ in range(N_SHUFFLE)]
    for rad in RADII:
        adj=csr_matrix(((d>0)&(d<=rad)).astype(np.int16))
        cnt,nall,own=profile(adj,g);other=(cnt>0).sum(axis=1)
        obs={'neighbors_mean':float(nall.mean()),'own_clone_neighbors_mean':float(own.mean()),'fraction_with_own_clone':float(np.mean(own>0)),'distinct_other_genets_mean':float(other.mean()),'fraction_no_other_genet':float(np.mean(other==0))}
        grid={}
        # Primary scenario plus sensitivity; shuffled baseline only for preselected p=.5 q=.3 and all-flowering.
        sh={str(q):[] for q in [.3,1.]};sh_neighbors=[]
        for gp in gs:
            cp,ap,op=profile(adj,gp);sh_neighbors.append(float(np.mean(op)))
            for q in [.3,1.]:
                v=scenario(cp,ap,op,.5,q)
                sh[str(q)].append(v.mean(axis=1).tolist())
        for pp in PS:
            for q in QS:
                v=scenario(cnt,nall,own,pp,q)
                s=summaries(v,g)
                s['own_clone_exclusion_increment']=float((v[1]-v[0]).mean())
                s['sex_correlation_increment']=float((v[2]-v[1]).mean())
                s['clone_synchrony_increment']=float((v[3]-v[2]).mean())
                if pp==.5 and q in [.3,1.]:
                    a=np.array(sh[str(q)])
                    s['size_preserved_shuffle_mean']=a.mean(axis=0).tolist()
                    s['size_preserved_shuffle_q025_975']=np.quantile(a,[.025,.975],axis=0).tolist()
                    s['observed_minus_shuffle_actual']=float(v[2].mean()-a[:,2].mean())
                grid[str((pp,q))]=s
        # 90-degree directional access, averaged over eight illustrative orientations.
        # No currents measured. Same locations and sex assumptions as primary.
        vec=xy[None,:,:]-xy[:,None,:]
        dirs=[]
        for angle in np.arange(8)*np.pi/4:
            sector=((d>0)&(d<=rad)&(vec[:,:,0]*np.cos(angle)+vec[:,:,1]*np.sin(angle)>=d*np.sqrt(.5)-1e-12))
            cp,ap,op=profile(csr_matrix(sector.astype(np.int16)),g)
            dirs.append(scenario(cp,ap,op,.5,.3).mean(axis=1))
        out[str(rad)]={'observed':obs,'shuffle_own_clone_neighbors_mean':float(np.mean(sh_neighbors)),'grid':grid,'directional_90deg_primary_mean':np.mean(dirs,axis=0).tolist()}
    return out
def selftest():
    # focal clone A with one other A and two ramets of B as neighbors.
    adj=csr_matrix(np.array([[0,1,1,1],[1,0,1,1],[1,1,0,1],[1,1,1,0]],np.int16));g=np.array([0,0,1,1])
    c,a,o=profile(adj,g);v=scenario(c,a,o,.5,.3)
    assert abs(v[0,0]-.85**3)<1e-12 and abs(v[1,0]-.85**2)<1e-12
    assert abs(v[2,0]-(1-.5*(1-.7**2)))<1e-12 and abs(v[3,0]-.85)<1e-12
    assert np.allclose(scenario(c,a,o,.5,1)[2],scenario(c,a,o,.5,1)[3])
def main():
    selftest();raw=m.read_source(sys.argv[1]);out={}
    for sheet,nn,ng in [('PLOTA',271,214),('PLOTB',395,255)]:
        a=pd.read_excel(io.BytesIO(raw),sheet_name=sheet,header=None).iloc[3:]
        assert len(a)==nn and not a.iloc[:,[0,1,*range(2,18),19,20]].isna().any().any()
        xy=a.iloc[:,[19,20]].to_numpy(float);assert len(np.unique(xy,axis=0))==nn and xy.min()==0 and xy.max()==20
        gmat=np.sort(a.iloc[:,2:18].to_numpy(int).reshape(-1,8,2),axis=2).reshape(-1,16)
        _,g=np.unique(gmat,axis=0,return_inverse=True);g=g.reshape(-1);assert len(np.unique(g))==ng
        out[sheet]={'ramets':nn,'genets':ng,'clone_size_quantiles':np.quantile(np.bincount(g),[0,.5,.9,1]).tolist(),'radii':getplot(xy,g)}
    r={'source_archive':m.ARCHIVE_SHA,'source_member':m.MEMBER_SHA,'data_doi':'10.5061/dryad.sn1h87s','scenario_columns':['independent_sex_each_ramet','exclude_focal_genet_only','clone_shared_sex_independent_flowering','clone_shared_sex_and_flowering'],'primary':{'radius_m':2,'male_genet_probability':.5,'flowering_probability':.3},'plots':out,'limits':['Enhalus dioecious; same exact MLG treated as same genet and sex, not verified sex identity. Published flowering sex ratio is ramet-level, not used as genet probability. Independent sexes across genets, iid per-ramet flowering or shared flowering are assumed counterfactuals. No measured flowering/sex map, actual pollen transfer, realized mating, or reproductive limitation.','Probability of zero hypothetical male flowering ramet among sampled neighbors, conditional on focal female, averaged over sampled ramets or equal genets. Not fertilization failure. Male flowers float at surface; radius/sector is illustrative and not a calibrated pollen kernel.','Shuffle preserves clone sizes and sampled positions, changes clone locations only. Reference quantiles not sampling CIs or causal inference. Two plots from one study, different sampled shoot densities; no replicated fragmentation effect.','Distinct from prior virtual loss geometry; no new removal simulations. Primary question is local sexual partner availability and the difference between independent and correlated sex/flowering.']}
    Path(sys.argv[2]).write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
    compact={k:{'ramets':v['ramets'],'genets':v['genets'],'radii':{rad:{'observed':x['observed'],'p05_q03':x['grid']['(0.5, 0.3)'],'p05_q1':x['grid']['(0.5, 1.0)'],'directional':x['directional_90deg_primary_mean']} for rad,x in v['radii'].items()}} for k,v in out.items()}
    print('MATE_JSON '+json.dumps(compact,allow_nan=False))
if __name__=='__main__':main()
