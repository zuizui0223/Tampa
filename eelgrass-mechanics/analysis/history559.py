import pandas as pd,requests,io,json,hashlib,fitz,re,concurrent.futures as cf
def emit(*x):print('R559',json.dumps(x,default=str))
def fetch(url):
 try:
  b=requests.get(url,timeout=65).content
  emit('download',url,len(b),hashlib.sha256(b).hexdigest())
  if b.startswith(b'PK'):
   open('obs559.xlsx','wb').write(b)
   for key,d in pd.read_excel(io.BytesIO(b),sheet_name=None).items():emit('sheet',key,d.shape,str(d.columns.tolist())[:260],str(d.iloc[:1].values.tolist())[:160])
  elif b.startswith(b'%PDF'):
   doc=fitz.open(stream=b,filetype='pdf')
   for n,page in enumerate(doc):
    t=' '.join(page.get_text().split())
    for m in list(re.finditer('dislodg|detach|cling|wash(ed)? off',t,re.I))[:1]:
     if re.search('flume|Caprella|amphipod',t,re.I):emit('pdf',n+1,t[max(0,m.start()-75):m.start()+170])
  else:emit('other',b[:85])
 except Exception as e:emit('error',str(e)[:150])
with cf.ThreadPoolExecutor(3) as ex:list(ex.map(fetch,['https://journals.plos.org/plosbiology/article/file?type=supplementary&id=info:doi/10.1371/journal.pbio.3001702.s011','https://pureadmin.uhi.ac.uk/ws/portalfiles/portal/3084813/Adrian_Macleod_thesis.pdf']))
for j in ['https://api.figshare.com/v2/articles/5809323']:
 for f in requests.get(j,timeout=40).json()['files']:
  emit('fig',f['name'],f['size'])
  b=requests.get(f['downloadUrl'],timeout=50).content
  open('obs559'+f['name'],'wb').write(b)
  emit('head',b[:250])
