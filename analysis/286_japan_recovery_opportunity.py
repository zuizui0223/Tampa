#!/usr/bin/env python3
"""Opportunity-conditioned test of prior local detection.
Analysis 286: frozen follow-up of 285; no causal recovery or clonal-memory claim.
Source pools are contemporaneous/prior other-station observations, not measured dispersal.
"""
import collections as C,datetime as D,hashlib,importlib.util,json,math
from pathlib import Path
import numpy as np
from sklearn.feature_extraction import DictVectorizer
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
sp=importlib.util.spec_from_file_location('m285',Path(__file__).with_name('285_japan_recovery_roles.py'));m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('japan_recovery_opportunity');O.mkdir(exist_ok=True)
SEEDS=[(20261202,False),(20261202,True),(20261203,False),(20261203,True)]
def avg(x):return float(np.mean(x)) if len(x) else None
def unique_visits(v):
    g=C.defaultdict(list)
    for a in v:g[m.key(a)].append(a)
    return {k:z[0] for k,z in g.items() if len(z)==1}
def station(a):return (a['site'],a['station'])
def neighborhood(a,tax,by,allowed):
    # same locality, within 5 km and 45 days, different station, explicit taxon.
    # A current survey snapshot is available before the next annual outcome.
    z=[]
    for b in by.get((a['site'],a['year']),[]):
        if station(a)==station(b) or station(b) not in allowed:continue
        if abs((a['day']-b['day']).days)>45 or m.m.m.dist(a,b)>5000 or tax not in b['panel']:continue
        z.append(float(b['x'][:,b['panel'].index(tax)].mean()))
    return (avg(z) or 0.,max(z,default=0.),len(z))
def make_rows(tr,h,names,by,allowed):
    rows=[]
    for a,b,c in tr:
        A,B=[np.array([h[m.key(z)][i] for z in (a,b,c)]) for i in (0,1)]
        oc=(A.sum(2)>0).mean(1);pa=A.mean(1);pb=B.mean(1)
        kind='decline' if oc[0]>=.3-1e-9 and oc[1]-oc[0]<=-.2+1e-9 else 'stable' if abs(oc[1]-oc[0])<=.1+1e-9 else 'other'
        for j,t in enumerate(a['panel']):
            ns=neighborhood(b,t,by,allowed);ps=neighborhood(a,t,by,allowed)
            ma,mb,pre=map(float,[pa[1,j],pb[1,j],pa[0,j]])
            post=float(pb[2,j]);name=names[t]
            active=ma+mb+ns[1]+ps[1]>1e-9
            feat={'taxon':name,'current_A':ma,'current_B':mb,'current_mean':(ma+mb)/2,'A2':ma*ma,'B2':mb*mb,
                  'current_A_count':str(round(10*ma)),'current_B_count':str(round(10*mb)),
                  'pool_current_mean':ns[0],'pool_current_max':ns[1],'pool_current_support':math.log1p(ns[2]),
                  'pool_previous_mean':ps[0],'pool_previous_max':ps[1],'pool_previous_support':math.log1p(ps[2]),
                  'pool_current_available':int(ns[2]>0),'pool_previous_available':int(ps[2]>0),
                  'community_pre':float(oc[0]),'community_current':float(oc[1]),'community_current_B':float((B[1].sum(1)>0).mean()),
                  'current_richness':float((pa[1]+pb[1]>0).sum()/len(a['panel'])),'kind':kind,
                  'depth':float(b['dep']),'lat':float(b['lat']/10),'lon':float((b['lon']-130)/10),'year':(b['year']-2010)/10,
                  'season_sin':math.sin(2*math.pi*b['day'].timetuple().tm_yday/366),'season_cos':math.cos(2*math.pi*b['day'].timetuple().tm_yday/366),
                  'taxon_current_'+name:(ma+mb)/2,'taxon_pool_'+name:ns[0]}
            hist={'prior_A':pre,'prior_detected':int(pre>0),'prior_x_current':pre*(ma+mb)/2,'prior_x_decline':pre*int(kind=='decline')}
            rows.append({'station':station(a),'region':m.m.reg(a['site']),'year':b['year'],'event':m.key(b),'taxon':name,'active':active,'prior':pre>0,'prior_declining':pre>=.2-1e-9 and pre-ma>=.2-1e-9,'mid':mb,'mid_a':ma,'post':post,'gain':max(post-mb,0),'kind':kind,'pool_current_n':ns[2],'pool_previous_n':ps[2],'pool_current_max':ns[1],'base':feat,'history':hist})
    return rows
def fit_predict(train,test,history,target):
    vec=DictVectorizer(sparse=False)
    def features(r):return r['base']|r['history'] if history else r['base']
    X=vec.fit_transform([features(r) for r in train]);Y=vec.transform([features(r) for r in test])
    sc=StandardScaler();X=sc.fit_transform(X);Y=sc.transform(Y)
    # Count-binomial quasi-likelihood. Gross gain headroom constrains expectation.
    denom=np.array([1-r['mid'] if target=='gain' else 1 for r in train])
    y=np.array([r[target] for r in train])
    assert (y>=-1e-9).all() and (y<=denom+1e-9).all()
    # Equal event weight (before headroom weight) and fixed L2 regularization.
    count=C.Counter(r['event'] for r in train);w=np.array([10*len(train)/len(count)/count[r['event']] for r in train])
    W=np.r_[w*y,w*np.maximum(denom-y,0)];Z=np.r_[np.ones(len(X)),np.zeros(len(X))]
    XX=np.concatenate([X,X]);ok=W>1e-12
    if len(set(Z[ok]))<2:return None
    model=LogisticRegression(C=.25,solver='lbfgs',max_iter=1000)
    model.fit(XX[ok],Z[ok],sample_weight=W[ok])
    assert model.n_iter_.max()<1000
    p=model.predict_proba(Y)[:,1]
    if target=='gain':p*=np.array([1-r['mid'] for r in test])
    return p
def metrics(rows,target):
    if not rows:return {'rows':0}
    groups=C.defaultdict(lambda:C.defaultdict(lambda:C.defaultdict(list)))
    for r in rows:groups[r['region']][r['station']][r['event']].append(r)
    reg={}
    for k,st in sorted(groups.items()):
        res=[]
        for _,ev in st.items():
            a=[]
            for z in ev.values():
                a.append([avg([(r[target]-r['pred_'+target+'_base'])**2 for r in z]),avg([(r[target]-r['pred_'+target+'_hist'])**2 for r in z])])
            res.append(np.mean(a,axis=0))
        x=np.mean(res,axis=0)
        reg[k]={'rows':sum(len(z) for e in st.values() for z in e.values()),'stations':len(st),'events':sum(map(len,st.values())),'mse_base':float(x[0]),'mse_hist':float(x[1]),'gain_pct':float(100*(x[0]-x[1])/x[0]) if x[0]>0 else None}
    a=avg([x['mse_base'] for x in reg.values()]);b=avg([x['mse_hist'] for x in reg.values()])
    o={'rows':len(rows),'regions':reg,'equal_region_mse_base':a,'equal_region_mse_hist':b,'gain_pct':100*(a-b)/a if a else None,'wins_regions':sum(x['mse_hist']<x['mse_base'] for x in reg.values())}
    if target=='gain':
        def share(f,cond):
            d=sum(r[f] for r in rows)
            return sum(r[f] for r in rows if r[cond])/d if d else None
        for f in ('gain','pred_gain_base','pred_gain_hist'):
            o[f+'_total']=sum(r[f] for r in rows)
            o[f+'_prior_share']=share(f,'prior');o[f+'_prior_declining_share']=share(f,'prior_declining')
        # descriptive calibration conditional on prior identity; not inferred preference.
        o['calibration_by_prior']={str(p):{'n':len(z),'observed':avg([r['gain'] for r in z]),'base':avg([r['pred_gain_base'] for r in z]),'history':avg([r['pred_gain_hist'] for r in z])} for p in (False,True) for z in [[r for r in rows if r['prior']==p]]}
    return o
def folds(tr,mode):
    st=sorted({station(b) for a,b,c in tr})
    if mode=='region':
        return [(k,[x for x in tr if m.m.reg(x[1]['site'])!=k],[x for x in tr if m.m.reg(x[1]['site'])==k]) for k in sorted({m.m.reg(x[1]['site']) for x in tr})]
    g=C.defaultdict(list)
    for k in st:g[m.m.reg(k[0])].append(k)
    assigned={}
    for k,z in sorted(g.items()):
        r=np.random.default_rng(286);order=r.permutation(len(z))
        for i,j in enumerate(order):assigned[z[j]]=i%5
    return [(str(k),[x for x in tr if assigned[station(x[1])]!=k],[x for x in tr if assigned[station(x[1])]==k]) for k in range(5)]
def evaluate(tr,h,names,by,mode):
    pred=[];audit=[];allstations={station(a) for z in by.values() for a in z}
    for k,train_tr,test_tr in folds(tr,mode):
        trainstations={station(b) for a,b,c in train_tr};teststations={station(b) for a,b,c in test_tr}
        assert not trainstations&teststations
        # For station folds, don't use held station measurements in any training covariate.
        # For region folds test region's known current/prior neighboring stations allowed.
        pool_train=allstations-teststations if mode=='station' else {s for s in allstations if m.m.reg(s[0])!=k}
        pool_test=pool_train if mode=='station' else {s for s in allstations if m.m.reg(s[0])==k}
        train=[r for r in make_rows(train_tr,h,names,by,pool_train) if r['active']]
        full_test=make_rows(test_tr,h,names,by,pool_test)
        support=C.Counter(r['taxon'] for r in train)
        positive=C.Counter(r['taxon'] for r in train if r['post']>0)
        known={t for t in support if support[t]>=5 and positive[t]>=2}
        test=[r for r in full_test if r['active'] and r['taxon'] in known]
        aud={'fold':k,'train_rows':len(train),'test_assessed':len(full_test),'test_active':sum(r['active'] for r in full_test),'test_supported':len(test),'train_supported_taxa':sorted(known),'decline_assessed_gain':sum(r['gain'] for r in full_test if r['kind']=='decline'),'decline_supported_gain':sum(r['gain'] for r in test if r['kind']=='decline')}
        audit.append(aud)
        if not test or len(train)<100:continue
        train=[r for r in train if r['taxon'] in known]
        for target in ('gain','post'):
            for hist,label in [(False,'base'),(True,'hist')]:
                p=fit_predict(train,test,hist,target)
                assert p is not None and np.isfinite(p).all()
                for r,x in zip(test,p):r['pred_'+target+'_'+label]=float(x)
        pred.extend(test)
    assert len({(r['event'],r['taxon']) for r in pred})==len(pred)
    panels={'all':pred,'decline':[r for r in pred if r['kind']=='decline'],'stable':[r for r in pred if r['kind']=='stable'],'current_zero':[r for r in pred if r['mid']==0 and r['mid_a']==0],'decline_current_zero':[r for r in pred if r['kind']=='decline' and r['mid']==0 and r['mid_a']==0]}
    return {'fold_audit':audit,'panels':{k:{t:metrics(z,t) for t in ('gain','post')} for k,z in panels.items()}}
def main():
    a,q,names=m.m.m.load();v=m.m.m.visits(a,q);assert len(v)==640
    u=unique_visits(v);by=C.defaultdict(list)
    for x in u.values():by[(x['site'],x['year'])].append(x)
    out={'source_sha256':m.m.m.HASH,'panels':{},'limits':['Candidate taxa are independently observed in focal current samples or other stations in current/prior survey; prior focal identity never determines inclusion. Test taxa must have >=5 eligible training rows and >=2 positive future detections. Excluded gains reported. Pool is observed same locality <=5km and <=45 days; no measured dispersal, abundance or seed bank.','Held region and held station results address spatial transfer, not forward temporal forecast. Test-region contemporaneous neighbors are allowed as predictors; held stations never used as training neighbor features. Station fold test pool uses training stations only. Adjacent triples and repeated taxa dependent; region-balanced MSE is descriptive, no independent p-value.','Gross positive frequency gain modeled directly as quasi-binomial fraction of remaining headroom; outcome is observed frequency, not true recovery. Current half A+B and species identity, pool, community history, depth, position, season and year form baseline; prior focal A frequency/history added alone. C=.25 fixed for both; observed prior share versus out-of-fold predicted share is calibration, not a causal preferential-regeneration effect.','Four split panels, exact subset and two spatial protocols overlap; sensitivities not independent replications. Within-station split samples may be spatially correlated. No protected manuscript changes.']}
    for exact in (False,True):
        tr=m.triples(v,exact);assert len(tr)==(240 if exact else 343)
        label='exact' if exact else 'primary';out['panels'][label]={}
        for seed,flip in SEEDS:
            if exact and seed!=20261202:continue
            h=m.halves(v,seed,flip)
            split=str(seed)+('-swap' if flip else '')
            out['panels'][label][split]={k:evaluate(tr,h,names,by,k) for k in ('region','station')}
            print('OPPORTUNITY_PANEL '+label+' '+split+' '+json.dumps(out['panels'][label][split],allow_nan=False),flush=True)
    (O/'results.json').write_text(json.dumps(out,indent=2,ensure_ascii=False,allow_nan=False)+'\n')
    summary={}
    for label,splits in out['panels'].items():
        summary[label]={}
        for s,modes in splits.items():
            summary[label][s]={}
            for mode,p in modes.items():
                a=p['fold_audit'];summary[label][s][mode]={'supported_decline_gain':sum(z['decline_supported_gain'] for z in a),'assessed_decline_gain':sum(z['decline_assessed_gain'] for z in a),'panels':{k:{t:{x:y for x,y in q.items() if x not in ('regions','calibration_by_prior')} for t,q in z.items()} for k,z in p['panels'].items()}}
    print('OPPORTUNITY_JSON '+json.dumps({'source_sha256':out['source_sha256'],'panels':summary,'limits':out['limits']},allow_nan=False),flush=True)
if __name__=='__main__':main()
