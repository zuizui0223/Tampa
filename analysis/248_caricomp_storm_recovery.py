#!/usr/bin/env python3
"""CARICOMP original cores: storm-bracketed stock change versus same-station seasonal reference.
No inferred seed bank, actual mortality, or randomized storm effect."""
import collections as C,csv,datetime as D,hashlib,io,json,math,sys,urllib.request as U,zipfile
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr
ARCH='1973ea3d22266d8b239a33a3e74ead0e0fab677f2cf5ce99af87ef57e5e9f132'
HASH={'caricomp_biomass.tsv':'b97f03a57f318e3e21dab923393081f4cd4d1ff776fa3412b49b0e1010303813','caricomp_productivity.tsv':'818abe20bb965ce9b52cebf49d36022b7c751e194f79860c0dbd28a299f50c54','back_sound_grass.xlsx':'a58174be8dfa9ed15b320b529e10805373d3fcc5db69c91f5d55f5acab12a795'}
STORM='https://www.ncei.noaa.gov/data/international-best-track-archive-for-climate-stewardship-ibtracs/v04r01/access/csv/ibtracs.since1980.list.v04r01.csv'
OUT=Path('caricomp_storm');OUT.mkdir(exist_ok=True)
def sha(b):return hashlib.sha256(b).hexdigest()
def parse(b):
    s=b.decode('utf-8-sig');assert '*/' in s
    return list(csv.reader(io.StringIO(s.split('*/',1)[1].strip('\r\n')),delimiter='\t'))
def mean(x):return float(np.mean(x)) if len(x) else None
def q(x):return list(map(float,np.quantile(x,[.25,.5,.75]))) if len(x) else None
def date(v):return D.date.fromisoformat(v)
def day(v):return date(v).toordinal()
def doy(v):return date(v).timetuple().tm_yday
def dd(a,b):return min(abs(doy(a)-doy(b)),365-abs(doy(a)-doy(b)))
def groups(a,fn):
    d=C.defaultdict(list)
    for x in a:d[fn(x)].append(x)
    return d
def dist(lat,lon,a,b):
    # Haversine distances in kilometers.
    p=np.deg2rad(np.asarray(a)-lat);l=np.deg2rad(np.asarray(b)-lon)
    h=np.sin(p/2)**2+np.cos(np.deg2rad(lat))*np.cos(np.deg2rad(a))*np.sin(l/2)**2
    return 2*6371.0088*np.arcsin(np.sqrt(np.clip(h,0,1)))
def load(archive):
    b=Path(archive).read_bytes();assert sha(b)==ARCH
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        raw={n:z.read(next(k for k in z.namelist() if Path(k).name==n)) for n in HASH}
    assert all(sha(b)==HASH[n] for n,b in raw.items())
    return raw
def biomass(raw):
    a=parse(raw);assert len(a)==1918 and len(a[0])==17 and a[0][11].startswith('T. testudinum abovegr') and a[0][14].startswith('Seagr biom below')
    qc=C.Counter();rowkey=C.defaultdict(list)
    for x in a[1:]:
        assert len(x)==17
        # Sample label + replicate within exact site/station/date, not global core ID.
        rowkey[tuple(x[i] for i in (2,3,4,5,6,8,1,7))].append(x)
    valid=[]
    for key,vs in rowkey.items():
        if len({tuple(v) for v in vs})>1:qc['conflicting_key_rows']+=len(vs);continue
        qc['identical_duplicate_rows']+=len(vs)-1;x=vs[0]
        try:
            d=date(x[8]);lat=float(x[9]);lon=float(x[10]);assert -90<=lat<=90 and -180<=lon<=180
            y=np.array([float(v) for v in x[11:17]]);assert np.isfinite(y).all() and (y>=0).all()
        except (ValueError,AssertionError):qc['missing_or_invalid_date_coord_biomass']+=1;continue
        valid.append({'site':x[3],'site_name':x[4],'station':x[5],'station_name':x[6],'date':d.isoformat(),'lat':lat,'lon':lon,'v':y})
    # Fixed location/date/station. No geographic coalescence of different coordinates.
    v=groups(valid,lambda x:(x['site'],x['station'],x['lat'],x['lon'],x['date']))
    visits=[]
    for k,a in sorted(v.items()):
        if len(a)<2:qc['less_than_two_cores']+=1;continue
        x=a[0];y=np.mean([z['v'] for z in a],axis=0);assert len(y)==6
        visits.append({k:x[k] for k in ('site','site_name','station','station_name','date','lat','lon')}|{'n':len(a),'ag':float(y[0]),'bg':float(y[1]),'other_ag':float(y[2]),'other_bg':float(y[3]),'total':float(y[:4].sum()),'other':float(y[2:4].sum()),'thalassia':float(y[:2].sum()),'algae':float(y[4:].sum())})
    return visits,{'provider_rows':len(a) if False else 1917,'valid_cores':len(valid),'visits':len(visits),'site_n':len(set(x['site'] for x in visits)),'station_coord_n':len(set((x['site'],x['station'],x['lat'],x['lon']) for x in visits)),'qc':dict(qc)}
def storms():
    p=OUT/'ibtracs.csv';h=hashlib.sha256();n=0
    with U.urlopen(U.Request(STORM,headers={'User-Agent':'Tampa-research/1.0','Accept-Encoding':'identity'}),timeout=100) as f,p.open('wb') as o:
        for b in iter(lambda:f.read(2**20),b''):
            n+=len(b);assert n<=200_000_000;h.update(b);o.write(b)
    rows=[];seen=set();qc=C.Counter()
    with p.open(encoding='utf-8-sig',newline='') as f:
        r=csv.DictReader(f);assert {'SID','ISO_TIME','LAT','LON','NATURE','TRACK_TYPE','WMO_WIND'}<=set(r.fieldnames)
        next(r)
        for x in r:
            if x['TRACK_TYPE'].strip().lower()!='main' or x['NATURE'].strip()!='TS':continue
            try:
                d=date(x['ISO_TIME'][:10]);la=float(x['LAT']);lo=float(x['LON']);assert -90<=la<=90 and math.isfinite(lo)
            except (ValueError,AssertionError):qc['invalid']+=1;continue
            if not 1992<=d.year<=2012:continue
            if not (-105<=lo<=-45 and 0<=la<=47):continue
            k=(x['SID'],x['ISO_TIME']);assert k not in seen;seen.add(k)
            try:w=float(x['WMO_WIND']);assert w>=0 and math.isfinite(w)
            except (ValueError,AssertionError):w=None;qc['missing_wmo']+=1
            rows.append((x['SID'],d.toordinal(),la,lo,w))
    assert len(rows)>2000
    p.unlink()
    with (OUT/'selected_tracks.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['SID','date_ordinal','lat','lon','WMO_WIND']);w.writerows(rows)
    return rows,{'url':STORM,'bytes':n,'sha256':h.hexdigest(),'selected_positions':len(rows),'storms':len(set(x[0] for x in rows)),'qc':dict(qc)}
def pairs(visits,tracks):
    out=[];rec=[]
    d=groups(visits,lambda x:(x['site'],x['station'],x['lat'],x['lon']))
    td=np.array([x[1] for x in tracks]);la=np.array([x[2] for x in tracks]);lo=np.array([x[3] for x in tracks]);sid=np.array([x[0] for x in tracks]);wind=np.array([np.nan if x[4] is None else x[4] for x in tracks])
    for k,vs in d.items():
        vs=sorted(vs,key=lambda x:x['date'])
        dst=dist(k[2],k[3],la,lo)
        def events(a,b,rad,wind34=False):
            ii=np.flatnonzero((td>day(a))&(td<day(b))&(dst<=rad)&((wind>=34) if wind34 else True))
            z=[]
            for s in sorted(set(sid[ii])):
                j=ii[sid[ii]==s];i=j[np.argmin(dst[j])]
                z.append({'id':str(s),'day':int(td[i]),'distance':float(dst[i]),'wmo_wind':float(wind[i]) if np.isfinite(wind[i]) else None})
            return z
        for i,(a,b) in enumerate(zip(vs[:-1],vs[1:])):
            days=day(b['date'])-day(a['date'])
            if not 14<=days<=455:continue
            # Exclude storm positions on survey calendar dates: time-of-day not known.
            if np.any(((td==day(a['date']))|(td==day(b['date'])))&(dst<=200)):continue
            near=events(a['date'],b['date'],100);near200=events(a['date'],b['date'],200)
            p={'site':a['site'],'station':a['station'],'coord':[a['lat'],a['lon']],'pre':a,'post':b,'days':days,'storms100':near,'storms200':near200,'storms50':events(a['date'],b['date'],50),'storms_wmo34':events(a['date'],b['date'],100,True)}
            # A single storm exposure, both brackets <=180 d; report any additional near-200 events.
            p['acute']=len(near)==1 and 1<=day(b['date'])-near[0]['day']<=180 and 1<=near[0]['day']-day(a['date'])<=180
            p['clean_control']=not near200
            out.append(p)
            if p['acute']:
                for c in vs[i+2:]:
                    lag=day(c['date'])-day(b['date'])
                    if lag>540:break
                    if not 30<=lag or dd(a['date'],c['date'])>60:continue
                    if events(b['date'],c['date'],200):continue
                    if np.any(((td==day(c['date'])))&(dst<=200)):continue
                    rec.append({'pair':p,'later':c,'days_post_later':lag})
                    break
    return out,rec
def changes(a,b):
    # Log(1+g/m2) stock changes; not a proportional survival rate.
    return {k:math.log1p(b[k])-math.log1p(a[k]) for k in ('ag','bg','thalassia','other_ag','other_bg','other','total','algae')}
def compare(ps,rad=100,bracket=180,initial=10,onlywind=False):
    ctrl=groups([p for p in ps if p['clean_control']],lambda p:(p['site'],p['station'],tuple(p['coord'])))
    rows=[];exposed=0
    for p in ps:
        k='storms_wmo34' if onlywind else 'storms'+str(rad);z=p[k]
        if len(z)!=1:continue
        a,b=p['pre'],p['post'];d=z[0]['day']
        if not 1<=d-day(a['date'])<=bracket or not 1<=day(b['date'])-d<=bracket:continue
        exposed+=1
        candidates=[r for r in ctrl[(p['site'],p['station'],tuple(p['coord']))] if dd(a['date'],r['pre']['date'])<=45 and dd(b['date'],r['post']['date'])<=45 and abs(p['days']-r['days'])<=60 and r['pre']['thalassia']>=initial]
        if a['thalassia']<initial or not candidates:continue
        # One fixed nearest-season reference; tie by duration and date, not response.
        c=min(candidates,key=lambda r:(dd(a['date'],r['pre']['date'])+dd(b['date'],r['post']['date']),abs(p['days']-r['days']),r['pre']['date']))
        e=changes(a,b);f=changes(c['pre'],c['post'])
        rows.append({'site':p['site'],'station':p['station'],'storm':z[0]['id'],'pair':p,'control':c,'delta':{k:e[k]-f[k] for k in e},'storm_change':e,'control_change':f,'cooccur':min(a['other'],c['pre']['other'])>=initial})
    def summ(a):
        # Equal site means. Site and storm overlap => descriptive, no independent CI.
        by=groups(a,lambda x:x['site'])
        fs=list(a[0]['delta']) if a else []
        bysite={s:{k:mean([x['delta'][k] for x in v]) for k in fs} for s,v in by.items()}
        return {'n':len(a),'sites':len(by),'storms':len({x['storm'] for x in a}),'site_mean_delta':{k:mean([x[k] for x in bysite.values()]) for k in fs},'by_site':bysite,'site_mean_thal_minus_other':mean([x['thalassia']-x['other'] for x in bysite.values()])}
    return {'exposed_bracketed_pairs':exposed,'all':summ(rows),'both_initial_other':summ([x for x in rows if x['cooccur']]),'rows':rows}
def recovery(rec):
    rows=[]
    for r in rec:
        p=r['pair'];a,b=p['pre'],p['post'];c=r['later']
        if a['thalassia']<10:continue
        x=changes(a,b);y=changes(b,c);z=changes(a,c)
        assert all(abs(x[k]+y[k]-z[k])<1e-10 for k in x)
        rows.append({'site':p['site'],'station':p['station'],'storm':p['storms100'][0]['id'],'pre':a,'post':b,'later':c,'loss':x,'rebound':y,'net':z,'days':r['days_post_later']})
    def summ(a):
        by=groups(a,lambda x:x['site']);fields=['ag','bg','thalassia','other','total'];bs={}
        for site,v in by.items():
            bs[site]={p:{k:mean([r[p][k] for r in v]) for k in fields} for p in ('loss','rebound','net')}
        return {'n':len(a),'sites':len(by),'storms':len({x['storm'] for x in a}),'site_equal':{p:{k:mean([v[p][k] for v in bs.values()]) for k in fields} for p in ('loss','rebound','net')},'by_site':bs}
    return {'all':summ(rows),'both_initial_other':summ([r for r in rows if r['pre']['other']>=10]),'rows':rows}
def stock_diagnostic(ps):
    # Fixed adjusted stock relationship: within-site changes in log next AG, controlling prior AG,
    # interval and annual sine/cos, site, not a causal trait effect. Require >=5 sites and >=30 pairs.
    # Compare same-site, same-date reference storm pairs; if insufficient no model.
    r=[p for p in ps if p['acute'] and p['pre']['ag']>0 and p['pre']['bg']>0]
    by=groups(r,lambda x:x['site'])
    if len(r)<30 or len(by)<5:return {'status':'INSUFFICIENT','n':len(r),'sites':len(by)}
    # Diagnostic only: residualize baseline BG and next AG against baseline AG and site + calendar.
    from numpy.linalg import lstsq
    sites=sorted(by)
    X=np.array([[1,math.log1p(x['pre']['ag']),x['days']/365,math.sin(doy(x['pre']['date'])*2*math.pi/365),math.cos(doy(x['pre']['date'])*2*math.pi/365),*[int(x['site']==s) for s in sites[1:]]] for x in r])
    bg=np.log1p([x['pre']['bg'] for x in r]);y=np.log1p([x['post']['ag'] for x in r]);u=bg-X@lstsq(X,bg,rcond=None)[0];v=y-X@lstsq(X,y,rcond=None)[0]
    if np.linalg.norm(u)<1e-10:return {'status':'INSUFFICIENT_VARIATION','n':len(r),'sites':len(by)}
    return {'status':'DESCRIPTIVE','n':len(r),'sites':len(by),'beta':float(u@v/(u@u)),'residual_r':float(np.corrcoef(u,v)[0,1])}
def productivity(raw):
    a=parse(raw);assert len(a)==3600 and len(a[0])==15
    qc=C.Counter();rows=[]
    for x in a[1:]:
        try:
            d=date(x[8]);la=float(x[9]);lo=float(x[10]);duration=float(x[11]);new=float(x[13]);old=float(x[14])
            assert -90<=la<=90 and -180<=lo<=180 and 0<duration<=60 and min(new,old)>=0 and math.isfinite(new+old)
        except (ValueError,AssertionError):qc['invalid_or_missing']+=1;continue
        rows.append({'site':x[3],'station':x[5],'date':d.isoformat(),'lat':la,'lon':lo,'daily_new':new/duration,'standing':old})
    return {'source_rows':3599,'valid_rows':len(rows),'site_n':len(set(r['site'] for r in rows)),'qc':dict(qc),'note':'Separate quadrats and dates. No linked growth inference at this stage.'}
def back_sound(raw):
    import openpyxl
    w=openpyxl.load_workbook(io.BytesIO(raw),data_only=True,read_only=True)
    a=list(w.worksheets[0].values);assert len(a)==230
    h=a[0];out=[];qc=C.Counter()
    for x in a[1:]:
        r=dict(zip(h,x))
        try:v=[float(r[k]) for k in ('mean.z','mean.h','mean.r','mean.all')];assert all(math.isfinite(y) and y>=0 for y in v)
        except (TypeError,ValueError,AssertionError):qc['redacted_or_missing']+=1;continue
        out.append({'site':r['site.uni'],'study':r['study'],'date':str(r['Date'])[:10],'year':r['Year'],'hurricane':r['Hurricane'],'prepost':r['Prepost_fct'],'days':r['Prepost_num'],'cover':v})
    c=groups(out,lambda x:(x['study'],x['site'],x['year']))
    paired=[]
    for k,v in c.items():
        b=[x for x in v if x['prepost']=='Before' and abs(x['days'])<=90];a=[x for x in v if x['prepost']=='After' and abs(x['days'])<=90]
        if not b or not a:continue
        # nearest actual survey date each side, no assumption permanent transects.
        d=max(x['date'] for x in b);e=min(x['date'] for x in a);b=[x for x in b if x['date']==d];a=[x for x in a if x['date']==e]
        y=np.mean([x['cover'] for x in b],0);z=np.mean([x['cover'] for x in a],0)
        paired.append({'key':k,'pre':d,'post':e,'type':b[0]['hurricane'],'n':[len(b),len(a)],'pre_cover':y.tolist(),'post_cover':z.tolist(),'change':(z-y).tolist()})
    return {'source_rows':len(a) if False else 229,'valid_rows':len(out),'qc':dict(qc),'paired':paired,'note':'Redacted rows not reconstructed; nonstandard survey timing and dominant-species habitat confounding.'}
def main():
    raw=load(sys.argv[1]);v,a=biomass(raw['caricomp_biomass.tsv']);t,s=storms();p,r=pairs(v,t)
    out={'source_archive':ARCH,'source_hashes':HASH,'biomass_audit':a,'storm_source':s,'pairs_n':len(p),'pairs_exposed_100':sum(bool(x['storms100']) for x in p),'pairs_clean':sum(x['clean_control'] for x in p),'visits':v,'pair_ledger':p,'matched':{str(k):compare(p,*k) for k in [(100,180,10,False),(50,180,10,False),(100,90,10,False),(100,180,1,False),(100,180,10,True)]},'recovery':recovery(r),'stock_diagnostic':stock_diagnostic(p),'productivity_audit':productivity(raw['caricomp_productivity.tsv']),'back_sound':back_sound(raw['back_sound_grass.xlsx']),'limits':['Other seagrass is pooled, mostly Syringodium per provider, not verified life-history or persistent bank. Destructive cores, not individuals. Stocks and log1p change, not survival or identified recolonization.','Storm center proximity 100km main tropical records; no physical damage, wind field, surge or cause. Dates bracket one 100km storm with both <=180 days; additional 200km storms possible. Exclude same-day exposure; recorded coordinates may represent site centroid.','Same station and exact coordinates, >=2 cores per date, date/season-matched no-200km-storm adjacent intervals. Matching chosen without outcome but prior positive thresholds and baseline composition may differ. Equal site weighting, repeated storms/sites; no causal or global claim.','Recovery third visit within 30–540 days and season within 60 days of baseline, no new recorded 200km storm; not necessarily true recovery. Baseline BG is stock, not allocation rate or reserve chemistry. No actual sexual/vegetative recruitment, no animal data.','Productivity source row discrepancy 3599 vs metadata 5900; audit only. Back Sound source redacted rows excluded; no fixed-transect inference.']}
    (OUT/'result.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    compact={k:v for k,v in out.items() if k not in ('visits','pair_ledger')}
    compact['matched']={k:{j:x for j,x in v.items() if j!='rows'} for k,v in out['matched'].items()}
    compact['recovery']={k:v for k,v in out['recovery'].items() if k!='rows'}
    print('CARICOMP_JSON '+json.dumps(compact,allow_nan=False))
if __name__=='__main__':main()
