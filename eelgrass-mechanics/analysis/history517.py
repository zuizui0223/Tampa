import requests,concurrent.futures as cf,pandas as pd,json,re
def emit(*x):print('R517',json.dumps(x))
qs=['"seagrass" AND "'+x+'"' for x in ['bite marks','grazing scars','leaf damage','mesoherbivory','amphipod','herbivory','Ulva','epiphyte biomass','herbivores','leaf loss']]+['"Zostera" AND "'+x+'"' for x in ['herbivory','grazing','grazer','epifauna','Ampithoe','epiphytes','macroalgae']]+['"Cymadusa" AND "seagrass"','"eelgrass" AND "herbivory"','"eelgrass" AND "grazing"']
def get(q):
 try:
  j=requests.get('https://api.datacite.org/dois',params={'query':q,'resource-type-id':'dataset','page[size]':200},timeout=25).json()
  emit('n',q,j['meta']['total'],len(j['data']))
  for x in j['data']:
   a=x['attributes'];t=a['titles'][0]['title']
   yield [x['id'],t,' '.join(v['description'] for v in a['descriptions']),q]
 except Exception as e:emit('err',q,str(e)[:80])
with cf.ThreadPoolExecutor(6) as pool: rows=sum(list(pool.map(lambda q:list(get(q)),qs)),[])
d=pd.DataFrame(rows,columns=['doi','title','description','first_query']).drop_duplicates('doi')
patterns=['amphipod|ampithoe|cymadusa|gammarus','epiphyt','macroalg|seaweed|ulva','bite mark|grazing scar|leaf damage|herbivor|grazing rate','elongation|growth|productivity|leaf area','time series|season|monthly|weekly|repeated|temporal|time-series']
for i,r in enumerate(patterns):d[str(i)]=(d.title+' '+d.description).str.contains(r,case=False).astype(int)
d['score']=d.iloc[:,4:].sum(1);d=d.sort_values('score',ascending=False);d.to_csv('catalogue517.csv',index=False)
emit('size',len(d),d.score.value_counts().to_dict())
for _,x in d[(d.score>=3)|d.title.str.contains('bite mark|scar|herbivor|mesograz',case=False)].head(90).iterrows():emit('cand',x.doi,x.title[:115],x.score)
