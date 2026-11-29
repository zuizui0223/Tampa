#!/usr/bin/env python3
"""NPS permanent-quadrat cover masking, separate from terminal early-warning endpoint."""
import collections as C, hashlib, importlib.util, json, sys
from pathlib import Path
import numpy as np
spec=importlib.util.spec_from_file_location('nps11',Path(__file__).with_name('11_nps_persistent_cover.py'))
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
def make_panel(rows):
    d=C.defaultdict(lambda:C.defaultdict(lambda:C.defaultdict(list)))
    dates=C.defaultdict(set);species=C.Counter();loc=C.defaultdict(set)
    for r in rows:
        k=(r['SGNetCode'],r['Transect']);y=r['Year'];q=r['Quadrat']
        assert 1<=q<=12
        dates[(k,y)].add(r['Date'].isoformat());species[r['Species']]+=1;loc[k].add(r['Location'])
        if r['Species']=='ZM' and r['PercentCover'] is not None:d[k][y][q].append((r['Date'].isoformat(),r['PercentCover']))
    assert all(len(v)==1 for v in loc.values())
    return d,dates,species,loc
def windows(d,dates,loc,strict,season,length=5):
    out=[]
    for k,ys in sorted(d.items()):
        for start in sorted(ys):
            yy=list(range(start,start+length))
            if not set(yy)<=ys.keys():continue
            if strict and any(len(dates[(k,y)])!=1 for y in yy):continue
            months=[int(v[5:7]) for y in yy for v in dates[(k,y)]]
            if season and max(months)-min(months)>2:continue
            qs=sorted(set.intersection(*(set(ys[y]) for y in yy)))
            if len(qs)<6:continue
            # Every retained q has numeric ZM cover in every observed year. No unobserved zeros.
            v=np.array([[np.mean([z[1] for z in ys[y][q]]) for q in qs] for y in yy])
            fine=float(abs(np.diff(v,axis=0)).sum(axis=0).mean())
            coarse=v.mean(axis=1);cp=float(abs(np.diff(coarse)).sum());end=float(abs(coarse[-1]-coarse[0]))
            assert fine+1e-8>=cp>=end-1e-8
            fineend=float(abs(v[-1]-v[0]).mean())
            # Two-operator Shapley accounting, spatial quadrat averaging and intermediate years omitted.
            assert fine+1e-8>=fineend>=end-1e-8
            time=((fine-fineend)+(cp-end))/2;space=((fine-cp)+(fineend-end))/2
            assert abs(time+space+end-fine)<1e-8
            out.append({'node':k,'location':next(iter(loc[k])),'years':yy,'q':qs,'cover':coarse.tolist(),'fine':fine,'coarse_path':cp,'fine_end':fineend,'end':end,'space':space,'time':time,'cover_span':float(np.ptp(coarse)),'endpoint_stable':end<=10,'full_stable':float(np.ptp(coarse))<=10})
    return out
def summarize(rows):
    if not rows:return {'n':0}
    def avg_by_node(rr):
        d=C.defaultdict(list)
        for r in rr:d[tuple(r['node'])].append(r)
        return {k:{field:float(np.mean([r[field] for r in v])) for field in ['fine','coarse_path','end','fine_end','space','time','cover_span','endpoint_stable','full_stable']} for k,v in d.items()}
    def summary(rr):
        by=avg_by_node(rr);z=list(by.values())
        a={k:float(np.mean([r[k] for r in z])) for k in z[0]}
        return {'windows':len(rr),'nodes':len(z),'mean_equal_node':a,'final_fraction_of_fine':a['end']/a['fine'] if a['fine'] else None,'end_fraction_of_coarse':a['end']/a['coarse_path'] if a['coarse_path'] else None,'spatial_share':a['space']/a['fine'] if a['fine'] else None,'temporal_share':a['time']/a['fine'] if a['fine'] else None,'endpoint_stable_windows':sum(r['endpoint_stable'] for r in rr),'endpoint_stable_but_variable':sum(r['endpoint_stable'] and not r['full_stable'] for r in rr)}
    result=summary(rows);result['locations']={k:summary([r for r in rows if r['location']==k]) for k in sorted({r['location'] for r in rows})}
    # Equal location weights as separate sensitivity.
    ll=list(result['locations'].values());result['equal_location_end_fraction_coarse']=float(np.mean([r['end_fraction_of_coarse'] for r in ll if r['end_fraction_of_coarse'] is not None])) if any(r['end_fraction_of_coarse'] is not None for r in ll) else None
    return result
def main():
    data=m.download();rows=m.parse_rows(data);assert len(rows)==6600
    annual=m.annualize(rows)
    assert len(annual)==240 and annual.node_id.nunique()==18 and annual.recorded_presence.all()
    assert len(m.consecutive(annual))==204
    canon=json.loads((m.ROOT/'results/nps_persistent_cover_v1.json').read_text())
    ns=m.node_sufficient(annual,'focal_mean_cover');assert len(ns)==15
    assert abs(m.pooled_slope(ns)-canon['quantitative_state']['cover_within_node_slope_per_year'])<1e-10
    d,dates,species,loc=make_panel(rows);audit={'rows':len(rows),'species_rows':dict(species),'numeric_ZM_rows':sum(len(a) for ys in d.values() for qq in ys.values() for a in qq.values()),'numeric_ZM_quadrat_years':sum(len(q) for ys in d.values() for q in ys.values()),'node_years_with_multiple_dates':sum(len(v)>1 for v in dates.values()),'node_years':len(dates),'source_sha256':hashlib.sha256(data).hexdigest()}
    res={'source':audit,'panels':{},'limits':['NPS 2316692 is a previously opened independent monitoring network, not untouched external validation and not a rerun of the terminal v2 loss endpoint.','Only measured numeric Zostera cover retained; missing or RM-only records not assigned zero. Same published quadrat ID across years, no repair of anomalous identifiers. Five consecutive annual dates with >=6 known permanent quadrats; all windows selected without using cover values, but overlapping and nonindependent.','Strict single survey date per transect-year and within-window calendar month span <=2 as season sensitivity. NPS checks focal cover only, not multispecies composition or taxonomic masking.','Ratios describe actual observed variation under aggregation; fixed quadrats reduce location mismatch but do not eliminate observation error. Five-year windows are not independent; no p-values or causal claims.']}
    for length in (5,4):
        for strict,season in [(True,False),(True,True),(False,False)]:
            rr=windows(d,dates,loc,strict,season,length);res['panels'][str((length,strict,season))]={'summary':summarize(rr),'rows':rr}
    Path(sys.argv[1]).write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
    print('NPS_MASK_JSON '+json.dumps({**res,'panels':{k:v['summary'] for k,v in res['panels'].items()}},allow_nan=False))
if __name__=='__main__':main()
