import pandas as pd,numpy as np,hashlib,urllib.request,json
from pathlib import Path
def get(repo,name,h):
    p=Path(name)
    if not p.exists():p.write_bytes(urllib.request.urlopen('https://raw.githubusercontent.com/'+repo+'/'+name,timeout=90).read())
    assert hashlib.sha256(p.read_bytes()).hexdigest()==h
    return pd.read_csv(p,encoding='latin1')
repo='lillian-aoki/EelgrassEpifaunaDisease/3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517/data/input'
d=get(repo,'EGWD_transect_data_v20230307_big_epi_with_BB_transect.csv','e3ede66706123fb51e27900dd1b8b255b6839b30c3cd54568e6f8ca6b9793e30')
b=get(repo,'combined_transect_survey_metrics.csv','ee8bd7c9612bd13a9d6ea230a7fb458a62691fdf209254764d5925d0084f2c91')
b['transect_unique_code']=b.Region+'.'+b.SiteCode+'.'+b.TidalHeight+b.Transect.astype(str)+'.'+b.Year.astype(str)
a=d.merge(b,on='transect_unique_code',validate='1:1')
assert (a.Region==a.region).all() and (a.year==a.Year).all()
a['site']=a.Region+'.'+a.SiteCode
a['S']=np.log2(a.BladeAreaMean*a.DensityShootsMean.where(a.DensityShootsMean>0))
a['I']=-.5*np.log2(a.DensityShootsMean.where(a.DensityShootsMean>0))
gap=1000/np.sqrt(a.DensityShootsMean.where(a.DensityShootsMean>0))-a.LongestBladeWidthMean
a['G']=np.log2(gap.where(gap>0))
a['P']=np.log2(a.LongestBladeLengthMean*a.LongestBladeWidthMean*a.DensityShootsMean.where(a.DensityShootsMean>0))
q=get('kskoehler10/Epifauna-group/feaa0d661a244987dc9a890685e6508856e17a7b','20230824_allepifauna_wide_macrophyte.csv','a7ba4e7f12bde168da74a81e61e3ac2fa5c970dfb33178aacffd395b29861264')
k='transect_unique_code'
full=q.copy()
full=full.drop_duplicates('quadrat_unique_code').copy()
full['AA']=full.filter(regex='^Aoroides ').sum(axis=1)
full['CC']=full.filter(regex='^Caprella ').sum(axis=1)
full['Q']=1
u=a.merge(full.groupby(k)[['AA','CC','Q']].sum(),on=k,validate='1:1')
u['block']=u.site_unique_code+u.TidalHeight
u=u[(u.LongestBladeWidthMean<=20)&u.G.notna()&u.S.notna()].copy()
u['delta']=np.log2((u.AA+.5)/(u.CC+.5))
u['logA']=np.log2((u.AA+.5)/u.Q)
u['present']=(u.AA>0).astype(float)
u['X']=np.log2(u.DensityShootsMean)
u['L']=np.log2(u.BladeAreaMean)
u['logC']=np.log2((u.CC+.5)/u.Q)
mass=full.groupby(k)[['Macroalgae.WetMass.g','Seagrass.WetMass.g']].mean()
u['M']=np.log2(1+u[k].map(mass.iloc[:,0]))
u['asinh']=np.arcsinh(u.AA/u.Q)/np.log(2)
from scipy.stats import t
bad=set(full.loc[full['Macroalgae.WetMass.g'].isna(),k])|set(q.loc[q.quadrat_unique_code.duplicated(False),k])
f=full[full[k].isin(u[k])].copy()
assert len(f)==982 and len(u)==498 and u.AA.sum()==3531
# Best & Stachowicz (2013), doi:10.1371/journal.pone.0057550, CC BY.
# S1 F and A read approximately, tube from Figs 3,5B. Last field is
# separate evidence about materials, not inferred from Ulva intake.
from itertools import product,combinations
traits={
'Ampithoe lacertosa':[13.0,1,17,'kelp_substrate'],
'Ampithoe valida':[2.6,1,9,'plant_material'],
'Caprella californica':[0,0,4,'no_tube'],
'Ischyrocerus anguipes':[0,1,1,'unknown'],
'Ericthonius brasiliensis':[0,1,2,'unknown'],
'Grandidierella japonica':[0,1,1,'mud_proxy'],
'Aoroides columbiae':[0.5,1,1.5,'unknown'],
'Allorchestes angusta':[1.5,0,1,'no_tube'],
'Pontogeneia rostrata':[0,0,1,'no_tube'],
'Caprella mutica':[0.15,0,3.5,'no_tube'],
'Protohyale frequens':[0.7,0,4,'no_tube']}
T=pd.DataFrame.from_dict(traits,orient='index',columns=['rate','tube','mass','material'])
T['food']=(T.rate>0).astype(int)
T['continuous']=np.log2(1+T.rate)
T['size']=np.log2(T.mass)
T['plant']=(T.material.isin(['plant_material','kelp_substrate'])).astype(int)
sp=list(T.index)
assert not f[sp].isna().any().any()
audit=f.groupby('region')[sp].sum().astype(int)
keep=list(audit.columns[audit.sum()>=20])
assert len(keep)==9
z=f[~f[k].isin(bad)].dropna(subset=['Seagrass.WetMass.g','Macroalgae.WetMass.g']).copy()
z=z[z.groupby(k)[k].transform('size')==2].copy()
z['site']=z[k].map(u.set_index(k).site)
z['block']=z[k]
z['M']=np.log2(1+z['Macroalgae.WetMass.g'])
z['L']=np.log2(1+z['Seagrass.WetMass.g'])
assert len(z)==962
u['effort']=np.log2(u.Q)
for s in sp:u[s]=u[k].map(f.groupby(k)[s].sum())
def slopes(mode='pair',omit=None):
    a=u if mode=='transect' else z
    cols=['M','L','X','effort'] if mode=='transect' else ['M','L']
    rows=[]
    for reg,group in a.groupby('region'):
        d=group[group.site!=omit].copy()
        y=d[sp].values
        d[sp]=np.log2((y+.5)/d.Q.values[:,None])
        if mode=='asinh':d[sp]=np.arcsinh(y)/np.log(2)
        if mode=='presence':d[sp]=(y>0).astype(float)
        h=d[cols+sp]-d.groupby('block')[cols+sp].transform('mean')
        b=np.linalg.lstsq(h[cols].values,h[sp].values,rcond=None)[0][0]
        for j,s in enumerate(sp):
            if group[s].sum()>0:
                rows.append([reg,s,int(group[s].sum()),int((group[s]>0).sum()),b[j]])
    return pd.DataFrame(rows,columns=['region','species','n','occ','b'])
def fit(d,terms,table=T,equal=True):
    # Partial out region intercepts, total weight 1 per species.
    a=table.loc[d.species,terms].to_numpy(float)
    reg=pd.get_dummies(d.region,dtype=float).values
    w=(1/np.sqrt(d.groupby('species').b.transform('size').values)) if equal else np.ones(len(d))
    x=np.column_stack([reg,a])*w[:,None]
    y=d.b.values*w
    if np.linalg.matrix_rank(x)<x.shape[1]:return None
    b=np.linalg.lstsq(x,y,rcond=None)[0]
    rss=((y-x@b)**2).sum()
    delta=[]
    for j in range(len(terms)):
        xx=np.delete(x,reg.shape[1]+j,axis=1)
        r=((y-xx@np.linalg.lstsq(xx,y,rcond=None)[0])**2).sum()
        delta.append(float(1-rss/r))
    return dict(terms=terms,beta=b[-len(terms):].tolist(),partial_R2=delta,species=d.species.nunique(),cells=len(d),regions=d.region.nunique())
def permutations(d,term,control):
    # Reassign the binary focal trait within strata of the other trait, by species.
    species=list(d.species.unique())
    x=T.loc[species]
    blocks=[list(combinations(g.index,int(g[term].sum()))) for _,g in x.groupby(control)]
    obs=fit(d,[term,control])['beta'][0]
    vals=[]
    for sets in product(*blocks):
        alt=T.copy()
        alt[term]=alt.index.isin(sum(sets,())).astype(int)
        v=fit(d,[term,control],alt)
        if v:vals.append(v['beta'][0])
    return dict(assignments=len(vals),p=float(np.mean(np.abs(vals)>=abs(obs)-1e-10)))
p=slopes()
d=p[p.species.isin(keep)]
terms=['food','tube']
models={'main':fit(d,terms),'all':fit(p,terms),'equal_cells':fit(d,terms,equal=False),
        'size':fit(d,terms+['size']),'continuous':fit(d,['continuous','tube']),
        'common':fit(d[d.occ>=5],terms),'BB':fit(d[d.region=='BB'],terms),
        'noBB':fit(d[d.region!='BB'],terms),'plant_proxy':fit(d,terms+['plant'])}
for mode in ['asinh','presence','transect']:
    h=slopes(mode)
    models[mode]=fit(h[h.species.isin(keep)],terms)
for key,a in [('species',d.species),('region',d.region),('genus',d.species.str.split().str[0])]:
    models['omit_'+key]={s:fit(d[a!=s],terms) for s in sorted(a.unique())}
perms={s:permutations(d,s,c) for s,c in [terms,terms[::-1]]}
# Represent unknown material states as alternatives only.
uncertain=list(T.loc[keep].query("material in ['kelp_substrate','unknown']").index)
scenarios={}
for seq in product([0,1],repeat=len(uncertain)):
    alt=T.copy()
    alt.loc[uncertain,'plant']=list(seq)
    scenarios[''.join(map(str,seq))]=fit(d,terms+['plant'],alt)
# Broader ambiguity: plant material need not be macroalgae, and mud
# association does not rule out plant fragments.
builders=list(T.loc[keep].query('tube==1').index)
wide={}
for seq in product([0,1],repeat=len(builders)):
    alt=T.copy()
    alt.loc[builders,'plant']=list(seq)
    wide[''.join(map(str,seq))]=fit(d,terms+['plant'],alt)
T['food_tube']=T.food*T.tube
models['interaction']=fit(d,terms+['food_tube'])
# Within-pair conditional Poisson likelihood, written as binomial split.
# Species-specific seagrass slopes, region intercepts for macroalgal slopes.
from scipy.special import expit
from scipy.optimize import minimize
def count_check(equal):
    left=z.sort_values([k,'quadrat_unique_code']).iloc[::2].reset_index(drop=True)
    right=z.sort_values([k,'quadrat_unique_code']).iloc[1::2].reset_index(drop=True)
    assert left[k].equals(right[k])
    r=pd.get_dummies(left.region,dtype=float).values
    inputs=[]
    for j,s in enumerate(keep):
        n=(left[s]+right[s]).values
        dm=(left.M-right.M).values[:,None]
        dw=(left.L-right.L).values[:,None]
        a=np.column_stack([dm*r,dw*np.eye(len(keep))[j],dm*T.loc[s,terms].values.astype(float)])
        inputs.append((a,n,left[s].values,np.full(len(n),n.sum() if equal else 1)))
    a,n,y,den=[np.concatenate(items) for items in zip(*inputs)]
    def calc(b):
        v=a@b
        return np.sum((n*np.logaddexp(0,v)-y*v)/den),a.T@((n*expit(v)-y)/den)
    res=minimize(calc,np.zeros(a.shape[1]),jac=True,method='BFGS',options={'gtol':1e-8})
    assert abs(res.jac).max()<1e-4
    return (res.x[-2:]/np.log(2)).tolist()
count_checks=dict(equal_species=count_check(True),individual=count_check(False))

# Meadow uncertainty conditional on the species panel and regional ranges.
B=[]
D=[]
for site in sorted(z.site.unique()):
    h=slopes(omit=site)
    B.append(fit(h[h.species.isin(keep)],terms)['beta'])
    D.append(fit(h[h.species.isin(keep)],terms+['plant'])['beta'])
se=np.std(B,axis=0)*np.sqrt(len(B)-1)
b=np.array(models['main']['beta'])
w=t.ppf(.975,len(B)-1)*se
models['main'].update(meadow_low=(b-w).tolist(),meadow_high=(b+w).tolist())
for key,samples in [('main',B),('plant_proxy',D)]:
    a=np.array(samples)
    difference=a[:,0]-a[:,-1]
    width=t.ppf(.975,len(a)-1)*difference.std()*np.sqrt(len(a)-1)
    point=models[key]['beta'][0]-models[key]['beta'][-1]
    models[key]['food_minus_last']=[point,point-width,point+width]
print(audit.to_string(),audit[keep].sum().sum(),z[keep].sum().sum())
for key,v in models.items():
    if not key.startswith('omit'):print(key,v)
print(perms,uncertain,[(s,np.round(v['beta'],3).tolist()) for s,v in scenarios.items() if v])
Path('food347.json').write_text(json.dumps(dict(traits=traits,kept=keep,builders=builders,wide=wide,count_checks=count_checks,audit=audit.to_dict('index'),paired=p.to_dict('records'),models=models,perms=perms,uncertain=uncertain,scenarios=scenarios),indent=2,allow_nan=False)+'\n')
