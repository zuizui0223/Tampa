#!/usr/bin/env python3
"""Retrieve documented public ADV data and inspect coordinates/time series, not a pollen model."""
import hashlib,json,urllib.request as U
from pathlib import Path
import numpy as np
from netCDF4 import Dataset
O=Path('flow_adv');O.mkdir(exist_ok=True)
URL='https://download.pangaea.de/dataset/995605/files/Acoustic_Doppler_Velocimetry.nc'
MD5='8147a5a45245cd01642b11c465693862'
def fetch(url,p,cap):
    sha=hashlib.sha256();md=hashlib.md5();n=0
    with U.urlopen(U.Request(url,headers={'User-Agent':'Tampa-seagrass/1.0','Accept-Encoding':'identity'}),timeout=70) as f,p.open('wb') as g:
        for b in iter(lambda:f.read(2**20),b''):
            n+=len(b);assert n<=cap;sha.update(b);md.update(b);g.write(b)
    return {'url':url,'bytes':n,'sha256':sha.hexdigest(),'md5':md.hexdigest()}
r={'doi':'10.1594/PANGAEA.995605','files':[]}
for name,url in [('method.pdf','https://download.pangaea.de/reference/140368/attachments/D995605_method_descr.pdf'),('ADV_parameter_table.pdf','https://download.pangaea.de/dataset/995605/files/ADV_parameter_table.pdf')]:
    try:
        p=O/name;a=fetch(url,p,3000000);assert p.read_bytes().startswith(b'%PDF');a['state']='ACQUIRED';r['files'].append(a)
    except Exception as e:r['files'].append({'url':url,'state':'STOP','reason':repr(e)})
try:
    p=O/'ADV.nc';a=fetch(URL,p,100000000);assert a['md5']==MD5
    with Dataset(p) as d:
        a['dimensions']={k:len(v) for k,v in d.dimensions.items()}
        a['attributes']={k:str(d.getncattr(k))[:2000] for k in d.ncattrs()}
        a['variables']={}
        for k,v in d.variables.items():
            rec={'dims':list(v.dimensions),'shape':list(v.shape),'dtype':str(v.dtype),'attributes':{n:str(v.getncattr(n))[:2000] for n in v.ncattrs()}}
            if v.size<=1000:
                arr=np.ma.asarray(v[:])
                rec['values']=str(arr.tolist())[:12000]
            a['variables'][k]=rec
        a['state']='ACQUIRED'
    r['adv']=a
except Exception as e:r['adv']={'url':URL,'state':'STOP','reason':repr(e)}
(O/'manifest.json').write_text(json.dumps(r,indent=2)+'\n');print('ADV_JSON '+json.dumps(r))
