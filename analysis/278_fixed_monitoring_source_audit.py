#!/usr/bin/env python3
"""Public CC-BY Darwin Core archive audit, no implied absences, no form bypass.
Japan: biodiversity center (doi:10.15468/12rqab), MarineGEO (doi:10.15468/mt7ggd).
No independent inference until exact station/replicate/protocol/quantity and panel are verified.
"""
import csv,collections as C,io,hashlib,json,re,urllib.request as U,zipfile,xml.etree.ElementTree as E
from pathlib import Path
O=Path('fixed_monitoring_audit');O.mkdir(exist_ok=True)
SRC={'japan':['https://ipt.kahaku.go.jp/archive.do?r=jobis-bdcj_mot-sb&v=1.31','https://www.godac.jamstec.go.jp/ipt/archive.do?r=bdcj_mot-sb&v=1.85'],'marinegeo':['https://ipt-obis.gbif.us/archive.do?r=marinegeo-seagrass-monitoring']}
FIELDS=['occurrenceID','eventID','parentEventID','locationID','locality','eventDate','year','month','day','samplingProtocol','sampleSizeValue','sampleSizeUnit','decimalLatitude','decimalLongitude','minimumDepthInMeters','maximumDepthInMeters','scientificName','scientificNameID','taxonRank','occurrenceStatus','organismQuantity','organismQuantityType','individualCount','measurementType','measurementUnit','measurementValue','measurementRemarks','eventRemarks','occurrenceRemarks','basisOfRecord','habitat']
CATEG=set(FIELDS)-{'occurrenceID','eventID','parentEventID','locationID','eventDate','decimalLatitude','decimalLongitude','organismQuantity','measurementValue','eventRemarks','occurrenceRemarks','measurementRemarks'}
def tag(e):return e.tag.rsplit('}',1)[-1]
def audit(raw):
    out={}
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert sum(x.file_size for x in z.infolist())<150_000_000
        names=z.namelist();meta=[n for n in names if n.rsplit('/',1)[-1]=='meta.xml'];assert len(meta)==1
        root=E.fromstring(z.read(meta[0]))
        for t in root:
            if tag(t) not in ('core','extension'):continue
            loc=[x.text for x in t.iter() if tag(x)=='location'];assert len(loc)==1
            target=[n for n in names if n==loc[0] or n.rsplit('/',1)[-1]==loc[0]];assert len(target)==1
            fs={int(x.attrib['index']):x.attrib.get('term','').rsplit('/',1)[-1] for x in t if tag(x)=='field' and 'index' in x.attrib}
            ids={int(x.attrib['index']):tag(x) for x in t if tag(x) in ('id','coreid')}
            fs={**ids,**fs};delim=t.attrib.get('fieldsTerminatedBy','\t').replace('\\t','\t')
            quote=t.attrib.get('fieldsEnclosedBy','"') or '"'
            r=csv.reader(io.StringIO(z.read(target[0]).decode(t.attrib.get('encoding','UTF-8'),errors='strict')),delimiter=delim,quotechar=quote)
            for _ in range(int(t.attrib.get('ignoreHeaderLines',0))):next(r)
            c={f:C.Counter() for f in set(fs.values())&set(FIELDS)};examples=[];n=0;bad=0
            for row in r:
                n+=1
                if len(row)<=max(fs):bad+=1;continue
                d={f:row[i] for i,f in fs.items() if f in FIELDS}
                for f,v in d.items():
                    if v.strip():c[f][v]+=1
                if len(examples)<12:examples.append({f:v for f,v in d.items() if v.strip()})
            out[target[0]]={'row_type':t.attrib.get('rowType'),'rows':n,'malformed_rows':bad,'fields':fs,'field_profiles':{f:{'nonnull':sum(v.values()),'distinct':len(v),'top_values':v.most_common(25 if f in CATEG else 5)} for f,v in c.items()},'examples':examples}
    return out
def main():
    result={}
    for name,urls in SRC.items():
        attempts=[]
        for url in urls:
            try:
                with U.urlopen(U.Request(url,headers={'User-Agent':'Tampa ecological data research; public archive access','Accept':'application/zip'}),timeout=40) as f:
                    raw=f.read(30_000_001);final=f.geturl()
                assert len(raw)<=30_000_000 and raw[:2]==b'PK'
                a=audit(raw)
                result[name]={'status':'verified_archive','url':url,'final_url':final,'bytes':len(raw),'sha256':hashlib.sha256(raw).hexdigest(),'tables':a,'earlier_attempts':attempts}
                break
            except Exception as e:attempts.append({'url':url,'error':str(e)[:350]})
        else:result[name]={'status':'not_acquired','attempts':attempts}
    (O/'audit.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
    print('FIXED_AUDIT_JSON '+json.dumps(result,ensure_ascii=False),flush=True)
if __name__=='__main__':main()
