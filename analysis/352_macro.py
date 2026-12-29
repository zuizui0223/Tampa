import requests,base64
r=requests.get('https://doi.pangaea.de/10.1594/PANGAEA.930967?format=textfile',timeout=70)
print("SOURCE",r.status_code,len(r.content))
if r.ok: print("CANADA",base64.b64encode(r.content).decode())
