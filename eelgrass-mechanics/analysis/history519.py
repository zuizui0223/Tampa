from pathlib import Path
import requests,json
def emit(*x):print('R519',json.dumps(x))
exec(Path('analysis/349_scales.py').read_text().split("k='transect_unique_code'")[0])
for t in [b,d,q]:emit('table',len(t),t.columns[:48].tolist(),t.filter(regex='(?i)graz|scar|bite').columns.tolist())
for r,sha in [('lillian-aoki/EelgrassEpifaunaDisease','3bed8c8ac81ed2ab6a13e1ddab45b3c5c682f517'),('kskoehler10/Epifauna-group','feaa0d661a244987dc9a890685e6508856e17a7b')]:
 j=requests.get('https://api.github.com/repos/'+r+'/git/trees/'+sha+'?recursive=1',timeout=30)
 if j.ok:
  for x in j.json()['tree']:
   if x['path'].lower().endswith(('.csv','.xlsx','.rds','.rdata')):emit(r,x['path'],x.get('size'))
emit('pan',b.groupby(['Region','Year']).size().to_csv())
