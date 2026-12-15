"""321. Diagnose loss of support in 320. Yarnall et al., BCO-DMO 891779.1 CC BY 4.0."""
import collections as C, importlib.util, json
from pathlib import Path
spec=importlib.util.spec_from_file_location('ten',Path(__file__).with_name('320_asu_ten_frame_body_size.py'))
t=importlib.util.module_from_spec(spec)
spec.loader.exec_module(t)
m,p=t.m,t.p
O=Path('asu_support')
O.mkdir(exist_ok=True)

def main():
    raw,meta=m.src('count')
    assert meta['sha256']==p.PIN['count']
    a=[r for r in raw if r['MaxN']=='n' and m.fnum(r['Frames_sampled'])==10]
    readers=sorted(set(r['Reader'] for r in a))
    groups=C.defaultdict(list)
    offsets=C.Counter()
    for r in a:
        key=(r['Site_ID'],p.day(r['Date']),m.month(r['Month']),p.cls(r['Class']),readers.index(r['Reader']) if r['Reader'].strip() else None)
        f,h,v=[m.fnum(r[x]) for x in ('Frame','FrameSample','L_cm')]
        offsets['missing' if None in (f,h) else str(min(6,int(abs(f-h))))]+=1
        groups[key].append([f,h,v,t.time_seconds(r['Time'])])
    report=dict(meta=meta,offset_hist_6_or_more=offsets,groups=len(groups),ordinary=len(a))
    print('SUPPORT',json.dumps(report))
    for k,z in groups.items():
        print('GROUP321',json.dumps([k,z],separators=(',',':')))
    (O/'results.json').write_text(json.dumps(dict(report=report,groups=list(groups.items())),indent=2))
if __name__=='__main__':main()
