import requests,concurrent.futures as cf,pandas as pd,json,re
def emit(*x):print('R506',json.dumps(x))
def get(q):
 try:
  u='https://api.datacite.org/dois'
  j=requests.get(u,params={'query':q,'resource-type-id':'dataset','page[size]':200},timeout=40).json()
  emit('q',q,j['meta']['total'],len(j['data']))
  for x in j['data']:
   a=x['attributes'];t=a['titles'][0]['title']
   yield [x['id'],t,' '.join(v['description'] for v in a['descriptions']),q]
 except Exception as e:emit('err',q,str(e)[:80])
queries=['("Zostera" OR "eelgrass") AND '+q for q in ['"mesograzer"','"epiphyte" AND "grazer"','"amphipod" AND "experiment"','"macroalgae" AND "herbivory"','"epiphytes" AND "growth" AND "grazing"','"Gammarus" AND "experiment"','"Ampithoe" AND "grazing"','"grazers" AND "mesocosm"','"grazer" AND "biomass"']]+['"seagrass" AND "mesograzers"','"seagrass" AND "epiphyte" AND "manipulation"','"seagrass" AND "grazing" AND "amphipod"','"Ampithoe" AND "diet"','"seagrass" AND "trophic cascade"','"seagrass" AND "epiphytes" AND "amphipods"','"epiphytic algae" AND "seagrass" AND "grazing"']
with cf.ThreadPoolExecutor(4) as pool: rows=sum(list(pool.map(lambda q:list(get(q)),queries)),[])
d=pd.DataFrame(rows,columns=['doi','title','description','first_query']).drop_duplicates('doi')
d.to_csv('inventory506.csv',index=False)
emit('size',len(d))
for i,x in d.iterrows():
 if re.search('graz|feed|epiphyt|cascad|herbiv|amphip|consumer|food web|trophic|mesocosm|manipulat',x.title,re.I):emit('candidate',x.doi,x.title[:115])
