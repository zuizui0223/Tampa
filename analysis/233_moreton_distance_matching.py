#!/usr/bin/env python3
"""Distance-standardized single-photo comparisons on same-date/year common support."""
import collections as C, hashlib, importlib.util, json, sys
from pathlib import Path
import numpy as np
spec=importlib.util.spec_from_file_location('split231',Path(__file__).with_name('231_moreton_split_photo.py'))
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
def pair(a,b,within=False):
    a=np.asarray(a,float);b=np.asarray(b,float)
    if within:
        i,j=np.triu_indices(len(a),1)
    else:
        i=np.repeat(np.arange(len(a)),len(b));j=np.tile(np.arange(len(b)),len(a))
    dd=m.distances(a[i],b[j])
    return i,j,dd
def unit(a,b,edges,min_pairs=5,min_unique=3):
    x,y,z=pair(a,b)
    i,j,u=pair(a,a,True);k,l,v=pair(b,b,True)
    rows=[]
    for lo,hi in zip(edges[:-1],edges[1:]):
        sel=(z[:,-1]>=lo)&(z[:,-1]<hi);p=(u[:,-1]>=lo)&(u[:,-1]<hi);q=(v[:,-1]>=lo)&(v[:,-1]<hi)
        if min(sel.sum(),p.sum(),q.sum())<min_pairs:continue
        if min(len(set(x[sel])),len(set(y[sel])),len(set(i[p])|set(j[p])),len(set(k[q])|set(l[q])))<min_unique:continue
        rows.append({'lo':lo,'hi':hi,'n_cross':int(sel.sum()),'n_within':[int(p.sum()),int(q.sum())],'between':z[sel].mean(axis=0).tolist(),'within':((u[p].mean(axis=0)+v[q].mean(axis=0))/2).tolist()})
    return rows,len(z),int((z[:,-1]<edges[-1]).sum())
def summary(rr):
    if not rr:return {'units':0}
    groups=C.defaultdict(lambda:C.defaultdict(list))
    for r in rr:groups[tuple(r['cell'])][r['period']].append(r)
    ca=[];wa=[]
    for c,ts in sorted(groups.items()):
        ca.append(np.mean([np.mean([r['between'] for r in z],axis=0) for z in ts.values()],axis=0))
        wa.append(np.mean([np.mean([r['within'] for r in z],axis=0) for z in ts.values()],axis=0))
    a=np.asarray(ca);b=np.asarray(wa)
    return {'units':len(rr),'coarse_cells':len(a),'fine_cells':len({tuple(r['fine']) for r in rr}),'matched_cross_pairs':sum(r['matched'] for r in rr),'cross_pairs_on_eligible_units':sum(r['total'] for r in rr),'metrics':{key:{'between':float(a[:,i].mean()),'within':float(b[:,i].mean()),'ratio':float(a[:,i].mean()/b[:,i].mean()) if b[:,i].mean()>0 else None,'cells_between_gt_within':int((a[:,i]>b[:,i]).sum())} for i,key in enumerate(m.METRICS)}}
def panel(ds,labels,edges,min_pairs,min_unique):
    rr=[];eligible=0;candidate_pairs=0;candidate_pairs_in_range=0
    for t in range(len(ds)-1):
        for c in sorted(set(ds[t])&set(ds[t+1])):
            for f in sorted(set(ds[t][c])&set(ds[t+1][c])):
                a=ds[t][c][f];b=ds[t+1][c][f]
                if min(len(a),len(b))<4:continue
                eligible+=1
                bins,total,near=unit(a,b,edges,min_pairs,min_unique)
                candidate_pairs+=total;candidate_pairs_in_range+=near
                if not bins:continue
                w=np.array([x['n_cross'] for x in bins],float)
                rr.append({'cell':c,'fine':f,'period':labels[t]+'__'+labels[t+1],'matched':int(w.sum()),'total':total,'between':np.average([x['between'] for x in bins],axis=0,weights=w).tolist(),'within':np.average([x['within'] for x in bins],axis=0,weights=w).tolist(),'bins':bins})
    s=summary(rr);s.update({'candidate_units':eligible,'candidate_pairs':candidate_pairs,'candidate_pairs_in_range':candidate_pairs_in_range,'fraction_cross_pairs_in_range_matched':s.get('matched_cross_pairs',0)/candidate_pairs_in_range if candidate_pairs_in_range else None,'edges':edges,'minimum_pairs':min_pairs,'minimum_distinct_photos':min_unique})
    return {'summary':s,'rows':rr}
def selftest():
    a=np.array([[20,20,0,0,0,0,0,float(i),0.] for i in range(4)]);b=a.copy();b[:,1]=0;b[:,2]=20
    bins,total,near=unit(a,b,[0,10],5,3)
    assert total==near==16 and len(bins)==1 and bins[0]['between'][0]==40 and bins[0]['within'][0]==0
def main():
    selftest();data=m.m.read(sys.argv[1]);labels=m.m.WINTER;res={'archive':m.m.ARCHIVE,'panels':{},'limits':['Same fine cell and adjacent actual campaigns. Within-date unordered pairs and cross-date pairs matched by distance bins; both within-date reference distributions must be estimable. Equal dates within reference; cross pair counts weight common bins; equal subcells then transitions then coarse cells.','Pairs reuse photos, grids overlap and estimates are descriptive; no p-values. Distance matching controls radial separation, not direction, true permanent plot identity, exact sampling locations, systematic survey routes, detection or seasonal confounding. GPS uncertainty makes <5m not exact repeated quadrats.','Single-photo differences not directly comparable to split means or previous path quantities. Common-support restrictions change target population. Not an error correction or causal mechanism.']}
    for coarse,shift,fine in [(200,0,50),(200,100,50),(200,0,25),(200,0,100)]:
        ds=[m.vector_groups(data[k],coarse,shift,fine) for k in labels]
        for edges in ([0,5,10,20,30,50,75,150],[0,5,10],[0,5],[0,10,20,40,80,160]):
            res['panels'][str((coarse,shift,fine,tuple(edges)))]=panel(ds,labels,edges,5,3)
    Path(sys.argv[2]).write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
    print('DIST_JSON '+json.dumps({**res,'panels':{k:v['summary'] for k,v in res['panels'].items()}},allow_nan=False))
if __name__=='__main__':main()
