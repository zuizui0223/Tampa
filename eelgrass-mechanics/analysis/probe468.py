import urllib.request as u,io,pandas as pd,json,zipfile,hashlib
for id in [14712025,10366932,1256186]:
 try:
  x=json.load(u.urlopen('https://zenodo.org/api/records/'+str(id),timeout=30))
  print('R468',json.dumps([id,x['metadata']['description'][:550],[(f['key'],f['size']) for f in x['files'][:15]]]))
  for f in x['files'][:6]:
   if f['size']>150000000:continue
   data=u.urlopen(f['links']['self'],timeout=80).read()
   assert 'md5:'+hashlib.md5(data).hexdigest()==f['checksum']
   if f['key'].endswith('xlsx'):
    for k,v in list(pd.read_excel(io.BytesIO(data),sheet_name=None,header=None).items())[:6]:
     print('R468',json.dumps([id,k,v.shape,v.iloc[:3,:9].to_csv(index=False,header=False)[:430]]))
   elif f['key'].endswith('.zip'):print('R468',json.dumps([id,zipfile.ZipFile(io.BytesIO(data)).namelist()[:15]]))
 except Exception as e:print('R468',json.dumps([id,str(e)]))
