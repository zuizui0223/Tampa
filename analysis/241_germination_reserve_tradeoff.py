#!/usr/bin/env python3
"""Published-summary conditional life-stage tradeoff, not fitted demographic selection."""
import csv, hashlib, io, json, math, sys, urllib.request as U, urllib.parse as P
from html.parser import HTMLParser
from pathlib import Path
# Tol 2020 thesis ch4 Table4.1 p64, Results pp67-68, methods pp61-62.
# Low temperature label 18 in Table4.1 vs 19±1 in Methods; use LOW, not 18/19 harmonization.
# pG model-based maximum germination; n is starting selected seeds, u is reported ungerminated tested.
# v is published viability among ungerminated, not pooled seed counts.
ROWS=[
 {'temp':'low','route':'animal','g':.73,'v':0.,'n':40,'u':8,'days':44},
 {'temp':'low','route':'plant','g':.29,'v':.98,'n':80,'u':56,'days':53},
 {'temp':'medium','route':'animal','g':.87,'v':0.,'n':30,'u':4,'days':22},
 {'temp':'medium','route':'plant','g':.20,'v':.97,'n':80,'u':62,'days':56},
 {'temp':'high','route':'animal','g':.83,'v':1.,'n':30,'u':5,'days':35},
 {'temp':'high','route':'plant','g':.36,'v':.90,'n':80,'u':45,'days':53}]
def calc(x,mode):
    # Common cohort identity only for reported-n scenario, conditional on no missing tested seeds.
    g=x['g'] if mode=='published_model' else (x['n']-x['u'])/x['n']
    b=(1-g)*x['v'];d=(1-g)*(1-x['v'])
    assert abs(g+b+d-1)<1e-12
    return {'germinated':g,'viable_ungerminated_proxy':b,'nonviable_ungerminated_proxy':d,'germinated_plus_viable_proxy':g+b}
def budget(g,b,q,r):
    return g*q+b*r
def threshold(a,p,eta=1):
    # eta: fraction of swallowed seeds represented by recoverable mature seeds; unmeasured.
    dg=eta*a['germinated']-p['germinated'];db=p['viable_ungerminated_proxy']-eta*a['viable_ungerminated_proxy']
    return {'delta_current_germination':dg,'lost_viable_reserve':db,'future_vs_current_threshold':dg/db if db>0 and dg>=0 else None,'plant_dominates_both':dg<=0 and db>=0}
def scenario(a,p,eta,safe,unsafe,goodprob):
    # Two-state illustrative environment. Each season's expected reproductive value per selected propagule.
    # safe/unsafe tuple (probability of eventual recruitment of current germinant, viable reserve).
    wa=[eta*budget(a['germinated'],a['viable_ungerminated_proxy'],*v) for v in (safe,unsafe)]
    wp=[budget(p['germinated'],p['viable_ungerminated_proxy'],*v) for v in (safe,unsafe)]
    xs=[i/1000 for i in range(1001)]
    def logfit(x):
        w=[x*u+(1-x)*v for u,v in zip(wa,wp)]
        if any(y<=0 for y in w):return -math.inf
        return goodprob*math.log(w[0])+(1-goodprob)*math.log(w[1])
    best=max(xs,key=logfit);lin=goodprob*(wa[0]-wp[0])+(1-goodprob)*(wa[1]-wp[1])
    return {'eta':eta,'prob_current_favorable':goodprob,'safe_current_future':safe,'unsafe_current_future':unsafe,'animal_returns':wa,'plant_returns':wp,'geometric_optimal_animal_fraction_grid':best,'geometric_return':math.exp(logfit(best)),'geometric_all_plant':math.exp(logfit(0)),'geometric_all_animal':math.exp(logfit(1)),'arithmetic_prefers':'animal' if lin>0 else 'plant' if lin<0 else 'tie'}
def main():
    out={'source':{'paper':'10.1111/btp.13001','thesis':'https://researchonline.jcu.edu.au/69070/1/JCU_69070_Tol_2020_thesis.pdf','dataset':'10.25903/5f1787ea11e4b','table':'Chapter 4 Table 4.1 p64, methods pp61-62, results pp67-68'},'inputs':ROWS,'modes':{},'limits':['Published summary inputs, not original replicate data. Excreted seeds selected mature and collected after gut passage; animal vs plant seed provenance and storage differ. Herbivore species cannot be separated. No swallowed denominator or estimate of animal-induced survival, no random assignment to gut passage.','Low-temperature Table4.1 label 18 vs methods 19±1; high animal treatment run 2015–16 vs others 2018–19. Temperature comparisons are scenarios, not fitted interaction.','Model germination and conditional reported viability may have different weighting; their product is a plug-in proxy, not a new observed joint fraction. Alternative n-u assumes all non-germinated seeds tested as methods state and no lost seeds; not verified count reconstruction. Reported viability percent not converted to integer counts.','q/r are assumed eventual recruitment per already germinated/viable ungerminated state; germinated is not established. eta is unknown preselection retention multiplier for original swallowed seed, not estimated from published study. No transfer to natural seeds produced or animal effect on flower production.','Geometric mean grid is illustrative two-state payoff model without persistent seed-bank dynamics, density dependence, genetic selection or environmental calibration. It is not a fitted evolution model or optimal dispersal rate. No new p-value or meta-analysis.']}
    for mode in ('published_model','reported_n_complement_sensitivity'):
        a={}
        for t in ('low','medium','high'):
            animal=next(x for x in ROWS if x['temp']==t and x['route']=='animal')
            plant=next(x for x in ROWS if x['temp']==t and x['route']=='plant')
            A,P=calc(animal,mode),calc(plant,mode)
            a[t]={'animal':A,'plant':P,'thresholds':[threshold(A,P,e)|{'eta':e} for e in (1,.8,.6,.4,.2)],
                'eta_break_even_immediate_only':P['germinated']/A['germinated'],
                'scenarios':[scenario(A,P,e,(.5,.1),(.05,.4),pr) for e in (1,.8,.6) for pr in (.25,.5,.75)]}
        out['modes'][mode]=a
    # Unit identity test and threshold equality on the declared primary.
    for v in out['modes']['published_model'].values():
        a,p=v['animal'],v['plant'];h=v['thresholds'][0]['future_vs_current_threshold']
        assert abs(budget(a['germinated'],a['viable_ungerminated_proxy'],.5,.5*h)-budget(p['germinated'],p['viable_ungerminated_proxy'],.5,.5*h))<1e-10
    Path(sys.argv[1]).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('ROUTE_JSON '+json.dumps(out,allow_nan=False))
if __name__=='__main__':main()
