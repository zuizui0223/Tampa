#!/usr/bin/env python3
"""Audit official OBIS Open Data source DwC-A mirror, NOT interpreted occurrence
Parquet (the latter may exclude absence records). CC BY 4.0 source:
Biodiversity Center of Japan, Ministry of the Environment, Monitoring Sites 1000.
OBIS dataset 8b13309c-3183-42c7-af95-68a13b4562bc, provider version 1.85 in registry.
https://github.com/iobis/obis-open-data documents the source archive layout.
"""
import importlib.util,hashlib,json,urllib.request as U,zipfile,io,csv,collections as C,xml.etree.ElementTree as E
from pathlib import Path
p=Path(__file__).with_name('278_fixed_monitoring_source_audit.py')
spec=importlib.util.spec_from_file_location('m278',p);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
m.FIELDS+=['fieldNumber','recordNumber','catalogNumber','verbatimLocality','verbatimDepth','verbatimEventDate','datasetName','georeferenceRemarks','identificationRemarks','measurementMethod','samplingEffort','habitat','dynamicProperties','type','recordedBy','preparations']
O=Path('japan_obis_mirror');O.mkdir(exist_ok=True)
URL='https://obis-open-data.s3.amazonaws.com/dwca/8b13309c-3183-42c7-af95-68a13b4562bc.zip'
with U.urlopen(U.Request(URL,headers={'User-Agent':'Tampa research; public OBIS source archive'}),timeout=90) as f:b=f.read(30_000_001);headers=dict(f.headers)
assert len(b)<=30_000_000 and b[:2]==b'PK'
# Bounded streamed read, no file extraction. Large archive is expected for ~190k records.
a={}
with zipfile.ZipFile(io.BytesIO(b)) as z:
    files=[{'name':x.filename,'bytes':x.file_size} for x in z.infolist()]
    print('JAPAN_ARCHIVE_MANIFEST '+json.dumps({'files':files,'sha256':hashlib.sha256(b).hexdigest()}),flush=True)
    assert sum(x.file_size for x in z.infolist())<600_000_000
    names=z.namelist();meta=[n for n in names if n.rsplit('/',1)[-1]=='meta.xml'];assert len(meta)==1
    root=E.fromstring(z.read(meta[0]))
    for t in root:
        if m.tag(t) not in ('core','extension'):continue
        loc=[x.text for x in t.iter() if m.tag(x)=='location'];assert len(loc)==1
        target=[n for n in names if n==loc[0] or n.rsplit('/',1)[-1]==loc[0]];assert len(target)==1
        fs={int(x.attrib['index']):x.attrib.get('term','').rsplit('/',1)[-1] for x in t if m.tag(x)=='field' and 'index' in x.attrib}
        fs.update({int(x.attrib['index']):m.tag(x) for x in t if m.tag(x) in ('id','coreid')})
        delim=t.attrib.get('fieldsTerminatedBy','\t').replace('\\t','\t');quote=t.attrib.get('fieldsEnclosedBy','"') or '"'
        counts={f:C.Counter() for f in set(fs.values())&set(m.FIELDS)};examples=[];n=0;bad=0
        with z.open(target[0]) as binf:
            rr=csv.reader(io.TextIOWrapper(binf,encoding=t.attrib.get('encoding','UTF-8'),newline=''),delimiter=delim,quotechar=quote)
            for _ in range(int(t.attrib.get('ignoreHeaderLines',0))):next(rr)
            for row in rr:
                n+=1
                if len(row)<=max(fs):bad+=1;continue
                d={f:row[i] for i,f in fs.items() if f in counts}
                for f,v in d.items():
                    if v.strip():counts[f][v]+=1
                if len(examples)<12:examples.append({f:v for f,v in d.items() if v.strip() and f!='recordedBy'})
        a[target[0]]={'row_type':t.attrib.get('rowType'),'rows':n,'malformed_rows':bad,'fields':fs,'field_profiles':{f:{'nonnull':sum(v.values()),'distinct':len(v),'top_values':v.most_common(12) if f!='recordedBy' else []} for f,v in counts.items()},'examples':examples}
r={'source':URL,'sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b),'files':files,'tables':a,'http_etag':headers.get('ETag') or headers.get('Etag'),'last_modified':headers.get('Last-Modified'),'limits':['Original occurrence records, not necessarily quantitative cover or fixed quadrat data. No inferred absences, no interpretation of record-number syntax without inspecting fields. Registry and archive row counts may differ.']}
(O/'audit.json').write_text(json.dumps(r,indent=2,ensure_ascii=False)+'\n')
print('JAPAN_MIRROR_JSON '+json.dumps(r,ensure_ascii=False),flush=True)
