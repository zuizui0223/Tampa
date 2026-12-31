exec(open('analysis/history535.py').read().split("emit('km'")[0].replace('R535','R542'))
import requests,concurrent.futures as cf
def test(u):
 try:
  r=requests.get(u,timeout=35);emit('test',u,r.status_code,r.text[:850])
 except Exception as e:emit('err',str(e)[:140])
with cf.ThreadPoolExecutor(4) as ex:
 list(ex.map(test,['https://tds.hycom.org/thredds/dodsC/GLBy0.08/expt_93.0/'+x+'.dds' for x in ['sur/2021','uv3z/2020','uv3z/2019','sur/2019']]+['https://ncss.hycom.org/thredds/ncss/GLBy0.08/expt_93.0/sur/2021/dataset.xml']))
qs=['"floating seaweed"','"kelp rafts"','"drifting macroalgae"','"floating macroalgae"','"rafting" AND "amphipod"','"Sargassum" AND "epifauna"','"drift algae"','"floating kelp"','"rafting" AND "kelp"','"pelagic Sargassum" AND "fauna"']
def cat(q):
 try:
  r=requests.get('https://api.datacite.org/dois',params={'query':q,'resource-type-id':'dataset','page[size]':100},timeout=40).json()
  for v in r['data']:
   a=v['attributes'];yield [v['id'],a['titles'][0]['title'],q,' '.join(x['description'] for x in a['descriptions'])]
 except Exception as e:emit('err',q,str(e)[:80])
with cf.ThreadPoolExecutor(4) as ex:
 df=pd.DataFrame(sum(ex.map(lambda q:list(cat(q)),qs),[]),columns=['doi','title','q','abstract']).drop_duplicates('doi')
df.to_csv('raft542.csv',index=False)
emit('size',len(df))
for _,x in df[(df.title+' '+df.abstract).str.contains('amphipod|epifauna|invertebrate|crustacea|faunal',case=False)].head(65).iterrows():emit('cand',x.doi,x.title[:95])
