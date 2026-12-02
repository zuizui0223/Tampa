#!/usr/bin/env python3
"""Audit official OBIS Open Data source DwC-A mirror, NOT interpreted occurrence
Parquet (the latter may exclude absence records). CC BY 4.0 source:
Biodiversity Center of Japan, Ministry of the Environment, Monitoring Sites 1000.
OBIS dataset 8b13309c-3183-42c7-af95-68a13b4562bc, provider version 1.85 in registry.
https://github.com/iobis/obis-open-data documents the source archive layout.
"""
import importlib.util,hashlib,json,urllib.request as U,zipfile,io
from pathlib import Path
p=Path(__file__).with_name('278_fixed_monitoring_source_audit.py')
spec=importlib.util.spec_from_file_location('m278',p);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
m.FIELDS+=['fieldNumber','recordNumber','catalogNumber','verbatimLocality','verbatimDepth','verbatimEventDate','datasetName','georeferenceRemarks','identificationRemarks','measurementMethod','samplingEffort','habitat','dynamicProperties','type','recordedBy','preparations']
O=Path('japan_obis_mirror');O.mkdir(exist_ok=True)
URL='https://obis-open-data.s3.amazonaws.com/dwca/8b13309c-3183-42c7-af95-68a13b4562bc.zip'
with U.urlopen(U.Request(URL,headers={'User-Agent':'Tampa research; public OBIS source archive'}),timeout=90) as f:b=f.read(30_000_001);headers=dict(f.headers)
assert len(b)<=30_000_000 and b[:2]==b'PK'
a=m.audit(b)
with zipfile.ZipFile(io.BytesIO(b)) as z:files=[{'name':x.filename,'bytes':x.file_size} for x in z.infolist()]
r={'source':URL,'sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b),'files':files,'tables':a,'http_etag':headers.get('ETag') or headers.get('Etag'),'last_modified':headers.get('Last-Modified'),'limits':['Original occurrence records, not necessarily quantitative cover or fixed quadrat data. No inferred absences, no interpretation of record-number syntax without inspecting fields. Registry and archive row counts may differ.']}
(O/'audit.json').write_text(json.dumps(r,indent=2,ensure_ascii=False)+'\n')
print('JAPAN_MIRROR_JSON '+json.dumps(r,ensure_ascii=False),flush=True)
