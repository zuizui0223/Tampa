import csv,urllib.request as http,zipfile,json,hashlib,statistics,math
from pathlib import Path
for url in ['https://zenodo.org/records/3755315/files/Dataset.zip?download=1','https://zenodo.org/api/records/3755315/files/Dataset.zip/content']:
    try:
        data=http.urlopen(url,timeout=45).read()
        assert hashlib.md5(data).hexdigest()=='a150bd06fc5a388f65990f806c6632b6'
        Path('biomech.zip').write_bytes(data)
        with zipfile.ZipFile('biomech.zip') as z:
            for n in z.namelist()[:25]:print('FILE364',n,z.getinfo(n).file_size)
        break
    except Exception as e:print('DOWNLOAD364',repr(e))
a=list(csv.DictReader(open('data/355/bco.csv')))
out={}
for i in range(0,len(a),7):
    b=a[i:i+7]
    for v,key,model,unit in [('wave_height','wave','','m'),('ocean_current_velocity','flow','&models=meteofrance_currents','km/h')]:
        u='https://marine-api.open-meteo.com/v1/marine?latitude='+','.join(r['Latitude'] for r in b)+'&longitude='+','.join(r['Longitude'] for r in b)+'&hourly='+v+'&start_date=2026-06-01&end_date=2026-07-31&cell_selection=sea'+model
        try:
            for r,e in zip(b,json.load(http.urlopen(u,timeout=60)),strict=True):
                assert e['hourly_units'][v]==unit
                x=e['hourly'][v]
                if len(x)!=1464 or None in x:continue
                lat,lon=float(r['Latitude']),float(r['Longitude'])
                km=111.2*math.hypot(lat-e['latitude'],(lon-e['longitude'])*math.cos(math.radians(lat)))
                out.setdefault(r['Site'],{})[key]=[round(statistics.mean(x),7),round(km,3),e['latitude'],e['longitude']]
        except Exception as exc: print('MARINE364',i,v,repr(exc))
for site,rec in out.items():print('SITE364',site,json.dumps(rec))
Path('zenmarine.json').write_text(json.dumps(out))
