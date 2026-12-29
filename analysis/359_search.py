import requests,concurrent.futures,json
from pathlib import Path
def fetch(t):
 i,q=t
 try:
  if Path(i).name.startswith('dc'):
   r=requests.get('https://api.datacite.org/dois',params={'query':q,'page[size]':200},timeout=45).json()['data']
   rows=[(x['id'],x['attributes']['titles'][0]['title']) for x in r if x['attributes']['types'].get('resourceTypeGeneral')=='Dataset']
  elif Path(i).name.startswith('dr'):
   r=requests.get('https://datadryad.org/api/v2/search',params={'q':q,'per_page':100},timeout=45).json()
   rows=[(x['identifier'],x['title']) for x in r['_embedded']['stash:datasets']]
  else:
   r=requests.get('https://api.gbif.org/v1/dataset/search',params={'q':q,'limit':100},timeout=45).json()['results']
   rows=[(x['key'],x['title']) for x in r if x['type']=='SAMPLING_EVENT']
  Path(i).write_text(json.dumps(rows));print(i,len(rows))
 except Exception as e: print(e)
queries=['seagrass AND epiphytes AND herbivores','seagrass AND epiphytes AND invertebrates','Zostera AND periphyton','eelgrass AND grazers','seagrass AND amphipoda','seagrass AND mesofauna','Zostera AND epiphyte','eelgrass AND epiphytes','seagrass AND macroalgal AND epiphyt*','Posidonia AND epifauna','seagrass AND epibiont','Thalassia AND epifauna','seagrass AND macrophytes AND invertebrates','Zostera AND epifaunal','eelgrass AND grazer','seagrass AND epiphytes AND grazer','seagrass AND "shoot density" AND invertebrate*','seagrass AND epiphytes AND fauna']
Path("data/359").mkdir(exist_ok=True,parents=True)
with concurrent.futures.ThreadPoolExecutor(6) as ex:list(ex.map(fetch,[('data/359/'+b+str(i),q) for b in ['dc','dr'] for i,q in enumerate(queries)]))
import csv
base=Path('data/359')
def collect():
    old={r['id'].lower() for r in csv.DictReader(open('data/357/catalog.csv'))}
    rows={}
    for i,q in enumerate(queries):
        for src in ['dc','dr']:
            for ident,title in json.loads((base/(src+str(i))).read_text()):
                ident=ident.removeprefix('doi:').lower()
                rows.setdefault(ident,[ident,title,int(ident not in old),[]])[-1].append(src+str(i))
    with (base/'catalog.csv').open('w') as stream:
        w=csv.writer(stream,lineterminator='\n')
        w.writerow(['id','title','new_identifier','query_indices'])
        for key,row in sorted(rows.items()):w.writerow(row[:-1]+[' '.join(row[-1])])
collect()
