import requests,io,pandas as pd,json
r=requests.get("https://doi.pangaea.de/10.1594/PANGAEA.959017?format=textfile",timeout=35)
print('R521',json.dumps(['pangaea',r.status_code,len(r.content),r.content.decode(errors='ignore').split('*/')[-1][:1050]]))
import requests,concurrent.futures as cf,pandas as pd,json,re
def emit(*x):print('R521',json.dumps(x))
qs=['"seagrass" AND "'+x+'"' for x in ['bite marks','grazing scars','leaf damage','mesoherbivory','amphipod','herbivory','Ulva','epiphyte biomass','herbivores','leaf loss']]+['"Zostera" AND "'+x+'"' for x in ['herbivory','grazing','grazer','epifauna','Ampithoe','epiphytes','macroalgae']]+['"Cymadusa" AND "seagrass"','"eelgrass" AND "herbivory"','"eelgrass" AND "grazing"']
qs=["\"seagrass\" AND \"herbivory\"","\"seagrass\" AND \"amphipod\"","\"seagrass\" AND \"mesoherbivory\"","\"seagrass\" AND \"grazing scars\"","\"seagrass\" AND \"bite marks\"","\"seagrass\" AND \"leaf damage\"","\"seagrass\" AND \"herbivores\"","\"Zostera\" AND \"epifauna\"","\"Zostera\" AND \"macroalgae\""]
def get(q):
 try:
  j=requests.get('https://api.datacite.org/dois',params={'query':q,'resource-type-id':'dataset','page[size]':100},timeout=42).json()
  emit('n',q,j['meta']['total'],len(j['data']))
  for x in j['data']:
   a=x['attributes'];t=a['titles'][0]['title']
   yield [x['id'],t,' '.join(v['description'] for v in a['descriptions']),q]
 except Exception as e:emit('err',q,str(e)[:80])
with cf.ThreadPoolExecutor(5) as pool: rows=sum(list(pool.map(lambda q:list(get(q)),qs)),[])
rows+=pd.read_csv("catalogue517.csv",keep_default_na=False).iloc[:,:4].values.tolist()
d=pd.DataFrame(rows,columns=['doi','title','description','first_query']).drop_duplicates('doi')
patterns=['amphipod|ampithoe|cymadusa|gammarus','epiphyt','macroalg|seaweed|ulva','bite mark|grazing scar|leaf damage|herbivor|grazing rate','elongation|growth|productivity|leaf area','time series|season|monthly|weekly|repeated|temporal|time-series']
for i,r in enumerate(patterns):d[str(i)]=(d.title.fillna("")+' '+d.description.fillna("")).str.contains(r,case=False).astype(int)
d['score']=d.iloc[:,4:].sum(1);d=d.sort_values('score',ascending=False);d.to_csv('catalogue521.csv',index=False)
emit('size',len(d),d.score.value_counts().to_dict())
for _,x in d[(d.score>=3)|d.title.str.contains('bite mark|scar|herbivor|mesograz',case=False)].head(90).iterrows():emit('cand',x.doi,x.title[:115],x.score)
