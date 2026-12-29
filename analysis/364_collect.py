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
            series=json.load(http.urlopen(u,timeout=60))
            for r,e in zip(b,[series] if isinstance(series,dict) else series,strict=True):
                assert e['hourly_units'][v]==unit
                x=e['hourly'][v]
                if len(x)!=1464 or None in x:continue
                lat,lon=float(r['Latitude']),float(r['Longitude'])
                km=111.2*math.hypot(lat-e['latitude'],(lon-e['longitude'])*math.cos(math.radians(lat)))
                out.setdefault(r['Site'],{})[key]=[round(statistics.mean(x),7),round(km,3),e['latitude'],e['longitude']]
        except Exception as exc: print('MARINE364',i,v,repr(exc))
for site,rec in out.items():print('SITE364',site,json.dumps(rec))
Path('zenmarine.json').write_text(json.dumps(out))
import io,xml.etree.ElementTree as ET
with zipfile.ZipFile('biomech.zip') as arc:
    for path in arc.namelist():
        if not path.startswith('Biomechanical'):continue
        with zipfile.ZipFile(io.BytesIO(arc.read(path))) as book:
            names=[e.attrib['name'] for e in ET.fromstring(book.read('xl/workbook.xml')).findall('.//{*}sheet')]
            strings=[''.join(s.itertext()) for s in ET.fromstring(book.read('xl/sharedStrings.xml'))]
            for i,n in enumerate(names,1):
                rows=[]
                for row in ET.fromstring(book.read(f'xl/worksheets/sheet{i}.xml')).findall('.//{*}row'):
                    d={}
                    for c in row.findall('{*}c'):
                        x=c.findtext('{*}v')
                        if x is not None:d[c.attrib['r'].rstrip('0123456789')]=strings[int(x)] if c.get('t')=='s' else x
                    if d:rows.append(d)
                print('SHEET364',path,n,len(rows),str(rows[:4])[:900])
                Path(path.split('/')[-1]+str(i)+'.json').write_text(json.dumps(rows))
