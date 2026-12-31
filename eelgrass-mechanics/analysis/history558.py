import pandas as pd,json,requests,concurrent.futures as cf
def emit(*x):print('R558',json.dumps(x))
qs=['"kelp" AND "decomposition"','"kelp" AND "buoyancy"','"macroalgae" AND "drag"','"kelp" AND "drag force"','"amphipod" AND "dislodgement"','"amphipod" AND "attachment strength"','"amphipod" AND "clinging"','"drift algae" AND "seagrass"','"amphipod" AND "consumption" AND "algae"','"Ulva" AND "decomposition"','"Sargassum" AND "drag"','"amphipod" AND "detachment"','"amphipod" AND "flume"']
def cat(q):
 try:
  r=requests.get('https://api.datacite.org/dois',params={'query':q,'resource-type-id':'dataset','page[size]':100},timeout=40).json()
  for v in r['data']:
   a=v['attributes'];yield [v['id'],a['titles'][0]['title'],q,' '.join(x['description'] for x in a['descriptions'])]
 except Exception as e:emit('err',q,str(e)[:80])
with cf.ThreadPoolExecutor(4) as ex:
 df=pd.DataFrame(sum(ex.map(lambda q:list(cat(q)),qs),[]),columns=['doi','title','q','abstract']).drop_duplicates('doi')
df.to_csv('raft558.csv',index=False)
emit('size',len(df))
for _,x in df[df.title.str.contains('drag|decompos|buoyan|dislodg|clinging|attachment strength|flume|detachment',case=False)].head(100).iterrows():emit('cand',x.doi,x.title[:95])
