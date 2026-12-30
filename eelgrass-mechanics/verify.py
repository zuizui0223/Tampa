"""Compare region-weighted results against the archived 402 run."""
import pandas as pd
import json
from pathlib import Path
for target,panel,n,sites,regions,avg,wins in json.loads(Path('results/history402.json').read_text())['stats']:
    p=pd.read_csv(f'pred402_{target}_{panel}.csv')
    assert len(p)==n and p.site.nunique()==sites
    r=p[list(avg)].sub(p.observed,axis=0).pow(2).groupby([p.region,p.site]).mean().groupby(level=0).mean()
    assert set(r.index)==set(regions)
    for name in ['raw','static','repeat','hour','recover']:
        delta=max(abs(r.loc[k,name]-regions[k][name]) for k in r.index)
        assert delta < (1e-7 if name in ['raw','static'] else 0.0005),(target,panel,name,delta)
    print('REPLAY',target,panel,n,sites,100*(1-r.hour.mean()/r.raw.mean()))
