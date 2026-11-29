#!/usr/bin/env python3
"""Observed neutral-marker compatibility neighborhoods; no realized mating or sex model."""
import collections as C,csv,hashlib,io,json,math,sys,urllib.request as U
from pathlib import Path
import numpy as np
URL='https://doi.pangaea.de/10.1594/PANGAEA.858533?format=textfile'
def load(out):
    with U.urlopen(U.Request(URL,headers={'User-Agent':'Tampa-public-genetic-data/1.0','Accept':'text/plain','Accept-Encoding':'identity'}),timeout=45) as f:b=f.read(8_000_001)
    assert len(b)<8_000_001
    (out/'858533.tsv').write_bytes(b)
    s=b.decode('utf-8-sig');assert '10.1594/PANGAEA.858533' in s and '*/' in s
    rr=list(csv.reader(io.StringIO(s.split('*/',1)[1].strip('\r\n')),delimiter='\t'));h=rr[0];rows=[x for x in rr[1:] if x]
    assert len(h)==25 and all(len(x)==25 for x in rows),(h,len(rows))
    for i,p in enumerate(['Sample label','Plot','Site','Event','Samp pos','Latitude','Longitude']):assert h[i].lower().startswith(p.lower()),(i,h[i])
    assert all(x.lower().startswith('pml') for x in h[7:])
    audit={'sha256':hashlib.sha256(b).hexdigest(),'provider_rows':len(rows),'header':h,'first_row':rows[0],'nonpositive_or_missing':C.Counter(),'invalid_location':0,'duplicate_keys':0}
    groups=C.defaultdict(list);bykey=C.defaultdict(list)
    for x in rows:bykey[(x[3],x[2],x[1],x[0])].append(x)
    audit['identical_duplicate_rows']=0;audit['conflicting_key_rows']=0;audit['conflicting_key_examples']=[]
    for key,vs in bykey.items():
        if len(vs)>1:audit['duplicate_keys']+=1
        if len({tuple(x) for x in vs})>1:
            audit['conflicting_key_rows']+=len(vs)
            if len(audit['conflicting_key_examples'])<5:audit['conflicting_key_examples'].append({'key':key,'n':len(vs),'rows':vs[:3]})
            continue
        audit['identical_duplicate_rows']+=len(vs)-1
        x=vs[0]
        if not all(key):audit['invalid_location']+=1;continue
        try:
            a=np.array([float(y) for y in x[7:]])
            assert np.isfinite(a).all() and np.all(a>0) and np.all(a==np.floor(a))
        except (ValueError,AssertionError):
            for i,y in enumerate(x[7:]):
                try:valid=math.isfinite(float(y)) and float(y)>0 and float(y).is_integer()
                except ValueError:valid=False
                if not valid:audit['nonpositive_or_missing'][str(i)+':'+y]+=1
            continue
        g=tuple(np.sort(a.astype(int).reshape(9,2),axis=1).ravel())
        groups[x[3]].append((x[2],x[1],x[0],g))
    audit['nonpositive_or_missing']=dict(audit['nonpositive_or_missing'])
    audit['complete_rows']=sum(map(len,groups.values()));audit['excluded_rows']=len(rows)-audit['complete_rows']
    audit['events']={k:len(v) for k,v in groups.items()}
    print('QC_JSON '+json.dumps(audit,allow_nan=False))
    assert len(groups)==4 and audit['complete_rows']>=300
    return groups,audit
def cross_h(g):
    # Expected offspring heterozygosity over 9 neutral diploid loci under random Mendelian gamete draw.
    a=np.asarray(g).reshape(-1,9,2)
    h=np.zeros((len(a),len(a)),float)
    for i in range(2):
        for j in range(2):h+=(a[:,None,:,i]!=a[None,:,:,j]).mean(axis=2)/4
    return h
def mean(x,w=None):
    a=np.asarray(x);return float(np.average(a,weights=w)) if len(a) else None
def analyze(rows,seed):
    G,g=np.unique(np.array([x[3] for x in rows]),axis=0,return_inverse=True);g=g.reshape(-1)
    n=len(g);ng=len(G);sizes=np.bincount(g);H=cross_h(G)
    site=C.defaultdict(list);plot=C.defaultdict(list)
    for i,(s,p,*_) in enumerate(rows):site[s].append(i);plot[(s,p)].append(i)
    group_lists={'plot':[plot[(x[0],x[1])] for x in rows],'site':[site[x[0]] for x in rows],'meadow':[list(range(n))]*n}
    counts={k:np.array([np.bincount(g[np.array(ix,dtype=int)],minlength=ng) for ix in a]) for k,a in group_lists.items()}
    for c in counts.values():c[np.arange(n),g]-=1
    focal_self=H[g,g]
    assert np.allclose(focal_self,(G.reshape(-1,9,2)[:,:,0]!=G.reshape(-1,9,2)[:,:,1]).mean(axis=1)[g]/2)
    def calc(H):
        rr={}
        for k,ct in counts.items():
            nn=ct.sum(axis=1);own=ct[np.arange(n),g];other=ct.copy();other[np.arange(n),g]=0;nd=(other>0).sum(axis=1)
            hm=H[g,:]
            h=np.divide((ct*hm).sum(axis=1),nn,out=np.full(n,np.nan),where=nn>0)
            hd=np.divide((other*hm).sum(axis=1),other.sum(axis=1),out=np.full(n,np.nan),where=other.sum(axis=1)>0)
            he=np.divide(((other>0)*hm).sum(axis=1),nd,out=np.full(n,np.nan),where=nd>0)
            c=np.divide(own,nn,out=np.full(n,np.nan),where=nn>0)
            rr[k]={'n':nn,'clone_fraction':c,'n_distinct':nd,'all_H':h,'other_H_ramet':hd,'other_H_genet':he}
        return rr
    r=calc(H);w=1/sizes[g]
    def summarize_scope(v):
        ok=v['n']>0;other=ok&(v['n_distinct']>0)
        return {'focals':int(ok.sum()),'with_other_genet':int(other.sum()),'no_other_genet':int((ok&~other).sum()),'mean_clone_fraction':mean(v['clone_fraction'][ok]),'mean_distinct_other_genets':mean(v['n_distinct'][ok]),'mean_expected_marker_H_all':mean(v['all_H'][ok]),'mean_expected_marker_H_other_equal_genet':mean(v['other_H_genet'][other])}
    def compare(a,b):
        x,y=r[a],r[b];ok=(x['n']>0)&(y['n']>0);sel=ok&(x['n_distinct']>0)&(y['n_distinct']>0)
        ch=x['clone_fraction'][sel];cl=y['clone_fraction'][sel];u=x['other_H_ramet'][sel];v=y['other_H_ramet'][sel];s=focal_self[sel]
        clone=(cl-ch)*(s-(u+v)/2);gen=(1-(ch+cl)/2)*(v-u);delta=y['all_H'][sel]-x['all_H'][sel]
        assert np.allclose(clone+gen,delta)
        dgen=y['other_H_genet'][sel]-x['other_H_genet'][sel]
        return {'matched_all_focals':int(ok.sum()),'all_H_delta':mean((y['all_H']-x['all_H'])[ok]),'eligible_other_both':int(sel.sum()),'same_support_delta':mean(delta),'clone_share_component':mean(clone),'other_genet_component':mean(gen),'other_equal_genet_delta':mean(dgen),'other_equal_genet_delta_focal_genet_weight':mean(dgen,w[sel]),'other_equal_genet_positive_fraction':mean(dgen>0),'eligible_genets':len(set(g[sel]))}
    comp={a+'__'+b:compare(a,b) for a,b in [('plot','site'),('site','meadow'),('plot','meadow')]}
    # Keep clone block locations and multiplicities; swap multilocus genotype identities only within size classes.
    # This is a descriptive conditional reference for marker similarity among different genets, not a mating null.
    sel=(r['plot']['n_distinct']>0)&(r['meadow']['n_distinct']>0);rng=np.random.default_rng(seed)
    bysize=[np.flatnonzero(sizes==s) for s in sorted(set(sizes))]
    ref=[]
    for _ in range(499):
        perm=np.arange(ng)
        for q in bysize:perm[q]=rng.permutation(q)
        z=calc(H[np.ix_(perm,perm)])
        ref.append(mean((z['meadow']['other_H_genet']-z['plot']['other_H_genet'])[sel],w[sel]))
    observed=comp['plot__meadow']['other_equal_genet_delta_focal_genet_weight']
    return {'ramets':n,'exact_genets':ng,'sites':len(site),'plots':len(plot),'max_clone_size':int(sizes.max()),'scope':{k:summarize_scope(v) for k,v in r.items()},'comparison':comp,'fixed_clone_geometry_marker_shuffle':{'observed':observed,'reference_mean':mean(ref),'reference_2.5_97.5':np.quantile(ref,[.025,.975]).tolist(),'draws':499,'genets_in_nontrivial_size_strata':sum(len(q) for q in bysize if len(q)>1)}}
def test():
    H=cross_h(np.array([[1,1]*9,[2,2]*9,[1,2]*9]))
    assert np.allclose(H,[[0,1,.5],[1,0,.5],[.5,.5,.5]])
def main():
    test();out=Path('muelleri_source');out.mkdir(exist_ok=True)
    g,a=load(out);v={'source':a,'meadows':{k:analyze(rows,20261129+i) for i,(k,rows) in enumerate(sorted(g.items()))},'limits':['Zostera muelleri is monoecious; not the Enhalus dioecious sex scenario. Exact marker MLG working clone labels; no parentage or Psex estimation. Nine neutral markers, Mendelian random gamete draws, not fitness, compatibility, seed set or actual gene flow.','Nested plot/site/meadow are sampled neighborhoods, not exact dispersal radii. Equal sampled donor ramet or genotype weighting, no flowering synchrony/pollen production measured. Focal sample excluded. Complete 9-locus records only.','Conditional different-genet comparisons use same focal shoots with distinct candidates in both neighborhoods. Same-genet crosses can still yield heterozygous offspring, and different genets may share alleles. Shuffles preserve clone geometry and size classes and are not biological randomization or population confidence intervals. Four meadows from one study; no inference from shoot count as independent geographic replication.','Original authors already reported nested genetic structure and local clonal spread; new narrow estimand is predicted marker heterozygosity of candidate crosses conditional on different genets, and arithmetic composition of clone vs distinct-genet contribution.']}
    (out/'result.json').write_text(json.dumps(v,indent=2,allow_nan=False)+'\n');print('MUELLERI_JSON '+json.dumps(v,allow_nan=False))
if __name__=='__main__':main()
