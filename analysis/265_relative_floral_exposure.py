#!/usr/bin/env python3
"""Cross-study conditional floral-to-vegetative length ratios, not actual canopy-relative flower height."""
import collections as C,hashlib,io,json,math,sys,zipfile,re
from pathlib import Path
import numpy as np,openpyxl
ARC='17c37e4550e129e9eef685499ef68a764b84e52400f381df57bdd3e517be3fcb'
RAW='19e2bcba6fc548418156c6cbe428827b5059ab263d6f391e9712c38f1393991e'
def sha(b):return hashlib.sha256(b).hexdigest()
def norm(x):return ' '.join(str(x or '').strip().lower().split())
def num(x):
    try:v=float(x);return v if math.isfinite(v) else None
    except (ValueError,TypeError):return None
def groups(a,k):
    d=C.defaultdict(list)
    for x in a:d[k(x)].append(x)
    return d
def load(path):
    b=Path(path).read_bytes();assert sha(b)==ARC
    with zipfile.ZipFile(io.BytesIO(b)) as z:raw=z.read(next(k for k in z.namelist() if Path(k).name=='turtle_meta.xlsx'))
    assert sha(raw)==RAW
    w=openpyxl.load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
    r=list(w['Data'].values);h=[str(x).strip() for x in r[0]]
    a=[dict(zip(h,v)) for v in r[1:] if any(x is not None for x in v)]
    assert len(a)==598 and len({r['Unique.ID'] for r in a})==598
    return a
def metric(v):
    # Strict allowlist. A maximum or mean blade length is a proxy, not vertical canopy.
    s=norm(v)
    if s in ('canopy height','seagrass canopy height','canopy h','canopy length'):return 'canopy_height'
    if s in ('leaf length','blade length','shoot length','leaf l','leaf height','blade height','shoot height','longest leaf length','mean leaf length','mean shoot length','max leaf length','maximum leaf length','mean blade length','max blade length','maximum blade length','leaf length per shoot','leaf length per ss','leaf length of longest leaf','length of longest leaf','longest leaf','maximum length of leaves','leaf length (maximum)','leaf length (mean)','mean leaf height','max shoot length','maximum shoot length','maximum canopy height','mean canopy height'):return 'length_proxy'
    return None
def row(r):
    a,b=num(r['Response.Mean_Grazed']),num(r['Response.Mean_Ungrazed'])
    if a is None or b is None or min(a,b)<=0:return None
    return {'id':str(r['Unique.ID']),'ref':str(r['Reference']).strip().lstrip('\ufeff'),'ref_short':str(r['Reference2']).strip(),'site':str(r['Study.Location']).strip(),'species':str(r['Focal.Species']).strip(),'genus':str(r['Focal.Genera']).strip(),'grazing':norm(r['Grazing.Type']),'duration':num(r['Experiment.Duration']),'var':str(r['Response.Var']).strip(),'units':str(r['Response.Units']).strip(),'grazed':a,'ungrazed':b,'ratio':a/b,'lr':math.log(a/b),'class':metric(r['Response.Var'])}
def summarize(a,threshold):
    if not a:return {'n':0,'studies':0}
    by=groups(a,lambda x:x['ref']);r=[{'ref':k,'ref_short':v[0]['ref_short'],'n':len(v),'geometric_mean_ratio':float(np.exp(np.mean([x['lr'] for x in v]))),'min_ratio':min(x['ratio'] for x in v),'max_ratio':max(x['ratio'] for x in v)} for k,v in sorted(by.items())]
    log=np.array([math.log(x['geometric_mean_ratio']) for x in r])
    return {'n':len(a),'studies':len(r),'equal_study_geometric_mean':float(np.exp(log.mean())),'study_ratio_range':[float(np.exp(log.min())),float(np.exp(log.max()))],'study_mean_ratio_below_threshold':sum(x['geometric_mean_ratio']<threshold for x in r),'rows_below_threshold':sum(x['ratio']<threshold for x in a),'study_summaries':r}
def main():
    a=load(sys.argv[1]);reps=[x for x in a if norm(x['Response.Cat'])=='reproductive fitness'];assert len(reps)==18
    # These source traits are style and stalk lengths, NOT whole floral height.
    sex={}
    for var in ('style length female','stalk length male'):
        r=[x for x in reps if norm(x['Response.Var'])==var];assert len(r)==1 and norm(r[0]['Grazing.Type'])=='natural'
        sex[var]=row(r[0])
    z=[row(x) for x in a if norm(x['Response.Cat'])=='morphology' and metric(x['Response.Var'])]
    z=[x for x in z if x is not None]
    catalog={}
    for k,v in groups([x for x in a if norm(x['Response.Cat']) in ('morphology','aboveground biomass')],lambda x:(norm(x['Response.Cat']),norm(x['Response.Var']))).items():
        catalog[str(k)]={'n':len(v),'refs':len({str(x['Reference']).strip() for x in v}),'units':sorted({str(x['Response.Units']) for x in v})}
    panels={'all':z,'natural': [r for r in z if r['grazing']=='natural'],'natural_thalassia':[r for r in z if r['grazing']=='natural' and norm(r['genus'])=='thalassia'],'natural_t_testudinum':[r for r in z if r['grazing']=='natural' and norm(r['species'])=='thalassia testudinum'],'natural_canopy_height':[r for r in z if r['grazing']=='natural' and r['class']=='canopy_height'],'same_reference':[r for r in z if r['ref']==sex['style length female']['ref']]}
    out={}
    for k,v in panels.items():
        out[k]={name:summarize(v,r['ratio']) for name,r in sex.items()}
    res={'source_archive':ARC,'source_sha256':RAW,'floral_length_proxies':sex,'morphology_catalog':catalog,'eligible_rows':z,'panels':out,'limits':['Source study flower style length and male stalk length are dimensions, not stigma/anther height above seabed. Sheath-minus-peduncle not substituted for canopy height. No exact joint canopy-height/floral-height data. Conditional algebra: if floral height scales by the proxy ratio f and canopy height scales by c, relative floral exposure scales f/c. The boundary c<f is hypothetical; not measured exposure or pollen delivery.','Other studies sampled different meadows/years and grazing treatments. Restrict direct length labels; canopy height separate, blade/shoot length are proxies not vertical height. No transfer of floral responses across species as fact. Equal reference geometric mean within panel, descriptive; repeated response rows not independent. No causal flow model, no biological inference that animal pollination increases.','Original meta workbook has 598 rows, not independently reconstructed published meta-analysis. Do not pool variances or infer sampling CI; sensitivity to exact labels, design. No claim of independent floral study replication.']}
    Path(sys.argv[2]).write_text(json.dumps(res,indent=2,allow_nan=False)+'\n');print('EXPOSURE_JSON '+json.dumps(res,allow_nan=False))
if __name__=='__main__':main()
