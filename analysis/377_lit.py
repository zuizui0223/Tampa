import urllib.request as url,urllib.parse as enc,pandas as pd,io,json,hashlib,re,time
def get(s):
 for i in range(3):
  try:
   with url.urlopen(url.Request(s,headers={'User-Agent':'Tampa-amphipod-research/1.0'}),timeout=18) as f:return f.read()
  except Exception:
   if i==2:raise
   time.sleep(1)
def api(s):return json.loads(get(s))
root='https://api.figshare.com/v2/'
for a in api(root+'collections/6841665/articles'):
 for f in api(root+'articles/'+str(a['id']))['files']:
  print(a['doi'],f['name'],flush=True)
  if not f['name'].lower().endswith('xlsx'):continue
  b=get(f['download_url'])
  assert hashlib.md5(b).hexdigest()==f['computed_md5']
  d=pd.read_excel(io.BytesIO(b))
  print('DATA377',a['doi'],f['computed_md5'],d.shape,d.count().to_dict(),flush=True)
  print(pd.read_excel(io.BytesIO(b),sheet_name=1,header=None).iloc[:65,:3].to_string(index=False)[:4300])
  d.to_csv('morph377.csv',index=False)
terms=['grip force','gripping force','clinging force','attachment strength','dislodgement force','pull-off force','grasping force','muscle cross-sectional area','physiological cross-sectional area','claw gape','claw opening','grip span','contact spacing','grasping pereopods','dactylus length','attachment force','tenacity','clinging behaviour']
out=[]
for t in terms:
 q='(TITLE_ABS:amphipod* OR TITLE_ABS:Caprella OR TITLE_ABS:Gammarus OR TITLE_ABS:Hyale OR TITLE_ABS:Jassa) AND "'+t+'"'
 try:
  x=api('https://www.ebi.ac.uk/europepmc/webservices/rest/search?'+enc.urlencode(dict(query=q,format='json',pageSize=1000)))
  print('SEARCH377',t,x['hitCount'])
  for r in x['resultList']['result']:out.append([t,r.get('doi'),r.get('pmcid'),r.get('title')])
 except Exception as e:print('ERROR377',t,str(e))
df=pd.DataFrame(out,columns=['term','doi','pmcid','title'])
df.to_csv('papers377.csv',index=False)
print('DISTINCT377',df.title.nunique())
for r in df.drop_duplicates('title').head(65).itertuples(): print(r.term,r.doi,str(r.title)[:100])
