import urllib.request as u,json
for id in [24117144,13026530]:
 d=json.load(u.urlopen(f'https://api.figshare.com/v2/articles/{id}'))
 print('R464',json.dumps([id,len(d['files']),[[f['name'],f['size'],f['id']] for f in d['files'][:32]]]))
