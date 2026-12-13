#!/usr/bin/env python3
"""320: use documented y/n MaxN flag and ordinary ten-frame recordings."""
import collections as C,datetime as D,importlib.util,json,math
from pathlib import Path
import numpy as np
sp=importlib.util.spec_from_file_location('a319',Path(__file__).with_name('319_asu_raw_length_audit.py'));p=importlib.util.module_from_spec(sp);sp.loader.exec_module(p);m=p.m
O=Path('asu_ten_frame');O.mkdir(exist_ok=True)
def time_seconds(s):
    for f in ('%H:%M:%S','%H:%M','%I:%M:%S %p','%M:%S'):
        try:
            t=D.datetime.strptime(s.strip(),f);return t.hour*3600+t.minute*60+t.second
        except ValueError:pass
    return None
def recording(a,framekey):
    g=C.defaultdict(list);q=C.Counter();class_levels=C.Counter(r['Class'] for r in a)
    flag_levels=C.Counter((r['MaxN'],r['Frames_sampled']) for r in a)
    for r in a:
        if r['MaxN'].strip().lower()!='n' or m.fnum(r['Frames_sampled'])!=10:q['not_ordinary_ten_frame']+=1;continue
        s=r['Site_ID'].strip();d=p.day(r['Date']);mon=m.month(r['Month']);cl=p.cls(r['Class']);rd=r['Reader'].strip()
        if not(s and d and cl and rd) or mon not in ('July','September'):q['missing_or_outside_metadata']+=1;continue
        if mon=='July' and not '2018-06-01'<=d<'2018-08-01':q['outside_prestorm_July_dates']+=1;continue
        if m.month(d)!=mon:q['campaign_calendar_month_difference_rows']+=1
        g[s,d,mon,cl,rd].append(r)
    out=[];frames_hist=C.Counter();spans=[]
    for key,z in sorted(g.items()):
        fs=C.defaultdict(list);tr=set();valid=True
        for r in z:
            v=m.fnum(r['L_cm']);f=m.fnum(r['Frame']);ff=m.fnum(r['FrameSample'])
            if v is None or v<0 or f is None or ff is None or int(f)!=f or int(ff)!=ff or abs(f-ff)>5:
                valid=False;break
            fs[int(ff if framekey=='FrameSample' else f)].append(v)
            tr.add((m.fnum(r['Per_cov']),m.fnum(r['Frag'])))
        if not valid:q['invalid_length_or_frame_recordings']+=1;continue
        frames_hist[len(fs)]+=1
        if len(fs)!=10:q['not_exactly_ten_frame_recordings']+=1;continue
        if any(0 in z and any(x>0 for x in z) for z in fs.values()):q['mixed_zero_positive_frames']+=1;continue
        if len(tr)!=1 or any(x is None for x in next(iter(tr))):q['conflicting_treatment']+=1;continue
        tim=[time_seconds(r['Time']) for r in z];tim=[v for v in tim if v is not None]
        if tim:spans.append(max(tim)-min(tim))
        # Distinct actual recording times can occur across the ten selected frames;
        # record the span; no unverified timestamp format assumptions used to filter.
        pos=[[x for x in a if x>0] for a in fs.values()];n=sum(map(len,pos));k=sum(bool(v) for v in pos)
        s,d,mon,cl,rd=key;c,f=next(iter(tr));out.append({'site':s,'date':d,'month':mon,'class':cl,'reader':rd,
            'cover':c,'percolation':f,'count':n,'positive_frames':k,'length':m.mean([m.mean(v) for v in pos if v]) if k else None})
    q.update(candidate_recordings=len(g),valid_recordings=len(out),valid_empty_recordings=sum(r['count']==0 for r in out))
    return out,{'counts':dict(q),'class_levels':dict(class_levels),'flag_levels':{str(k):v for k,v in flag_levels.items()},'unique_frames_hist':dict(frames_hist),'time_span_seconds_quantiles':np.quantile(spans,[0,.25,.5,.75,1]).tolist() if spans else [],
        'valid_by_month_class':{str(k):v for k,v in C.Counter((r['month'],r['class']) for r in out).items()},
        'valid_by_month_actual_date':{str(k):v for k,v in C.Counter((r['month'],r['date']) for r in out).items()}}
def compare(a,mon,mat,same,k,endpoint,require_size=True):
    z=C.defaultdict(list);tr={}
    for r in a:
        if r['month']!=mon or r['class'] not in ('LP',mat):continue
        if require_size and r['positive_frames']<k:continue
        key=(r['site'],r['date'] if same else mon,r['reader'],r['class']);z[key].append(r[endpoint])
        tr[r['site']]=(r['cover'],r['percolation'])
    led=C.defaultdict(list)
    for (s,d,rd,c),v in sorted(z.items()):
        if c!='LP' or (s,d,rd,mat) not in z:continue
        led[s].append((m.mean(v),m.mean(z[s,d,rd,mat])))
    rows=[]
    for s,v in sorted(led.items()):
        l=m.mean([a for a,b in v]);n=m.mean([b for a,b in v]);c,f=tr[s]
        rows.append({'site':s,'month':mon,'LP':l,'matrix':n,'difference':l-n,'cover':c,'percolation':f,'reader_date_contrasts':len(v)})
    return rows
def main():
    a,sm=m.src('count');assert sm['sha256']==p.PIN['count']
    h,hm=m.src('canopy');assert hm['sha256']==p.PIN['canopy'];height,ha=m.canopy(h)
    out={'sources':{'count':sm,'canopy':hm},'panels':{},'status':'EXECUTED'}
    for frame in ('FrameSample','Frame'):
        r,q=recording(a,frame);out['panels'][frame]={'audit':q,'contrasts':{}}
        for mon in ('July','September'):
            for mat in ('NP','IP'):
                for same,k in ((True,3),(False,3),(True,5)):
                    l=compare(r,mon,mat,same,k,'length');n=compare(r,mon,mat,same,k,'count');alln=compare(r,mon,mat,same,k,'count',False)
                    assert {x['site'] for x in l}=={x['site'] for x in n}
                    out['panels'][frame]['contrasts'][str((mon,mat,same,k))]={'length_cm':m.summarize(l),'count_same_size_support':m.summarize(n),'count_all_complete':m.summarize(alln),'canopy_association':m.regression(l,height),'length_rows':l}
    out['limits']=['Per source metadata MaxN=n ordinary ten random frames, 0 cm explicit no fish; average positive lengths within nominal FrameSample, then positive-frame means per complete recording. Frame variant is sensitivity, not selected based on outcome. Count is cumulative positive measurement rows, repeated fish possible, not unique animals.','Site/date/class/reader grouping approximates one recording when exactly ten distinct frame labels. No independently verified recording IDs; time-span audit and frame variant evaluate support. Size conditional on at least three fish-positive frames and both habitats; no individual fish identity or species.','July campaign observation dates before August, September mixed disturbance context, not pre-storm equivalent. Canopy is landscape-month context, not local physical gaps. No causal habitat preference.']
    (O/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('TEN_FRAME_JSON '+json.dumps(out,allow_nan=False),flush=True)
if __name__=='__main__':main()
