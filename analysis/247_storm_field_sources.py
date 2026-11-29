#!/usr/bin/env python3
"""Acquire public CARICOMP and hurricane field data, preserving original bytes."""
import collections as C,concurrent.futures as F,csv,hashlib,io,json,urllib.request as U
from pathlib import Path
import openpyxl
O=Path('storm_field_sources');O.mkdir(exist_ok=True)
SRC={'caricomp_biomass':('https://doi.pangaea.de/10.1594/PANGAEA.989872?format=textfile',None),'caricomp_productivity':('https://doi.pangaea.de/10.1594/PANGAEA.990029?format=textfile',None),'back_sound_grass':('https://raw.githubusercontent.com/yszhang-fish/hurricane_fish/22d67daeeabe2f921d8d9a6a9b7c8abc7b3e9337/SGdata_PC_Combo_redacted.xlsx','8893b0c1be22074c187b1260dfa4c93903e52dbb'),'back_sound_storm':('https://raw.githubusercontent.com/yszhang-fish/hurricane_fish/22d67daeeabe2f921d8d9a6a9b7c8abc7b3e9337/storms_ace_fish.xlsx','bb77ee607dd4ad8b943c2d89f01d7426933950cd')}
def get(k,v):
    url,blob=v;r={'url':url}
    try:
        with U.urlopen(U.Request(url,headers={'User-Agent':'Tampa-research/1.0','Accept-Encoding':'identity'}),timeout=50) as f:b=f.read(20_000_001)
        assert len(b)<=20_000_000
        if blob:assert hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()==blob
        n=k+('.xlsx' if blob else '.tsv');(O/n).write_bytes(b)
        r.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),file=n)
        if blob:
            w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
            r['sheets']={}
            for s in w:
                rows=[list(x) for x in s.values if any(y is not None for y in x)]
                r['sheets'][s.title]={'rows':len(rows),'first':[list(map(str,x)) for x in rows[:5]],'last':[list(map(str,x)) for x in rows[-2:]]}
        else:
            s=b.decode('utf-8-sig');assert '*/' in s and 'PANGAEA.' in s
            t=list(csv.reader(io.StringIO(s.split('*/',1)[1].strip('\r\n')),delimiter='\t'))
            assert len(t)>500 and all(len(x)==len(t[0]) for x in t)
            r.update(header=t[0],rows=len(t)-1,first=t[1:6],last=t[-2:],metadata=s.split('*/',1)[0][-8000:])
            r['missing_by_column']=[sum(not x[i].strip() for x in t[1:]) for i in range(len(t[0]))]
        r['status']='ACQUIRED'
    except Exception as e:r.update(status='STOP',reason=repr(e))
    return k,r
def main():
    with F.ThreadPoolExecutor(max_workers=4) as pool:res=dict(pool.map(lambda p:get(*p),SRC.items()))
    (O/'manifest.json').write_text(json.dumps(res,indent=2)+'\n')
    print('FIELD_SOURCE '+json.dumps(res))
if __name__=='__main__':main()
