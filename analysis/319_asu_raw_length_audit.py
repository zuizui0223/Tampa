#!/usr/bin/env python3
"""319: raw fish length grain audit, not a species-size proxy."""
import collections as C,csv,datetime as D,hashlib,html,importlib.util,io,json,math,re,urllib.request as U
from pathlib import Path
import numpy as np
sp=importlib.util.spec_from_file_location('m318',Path(__file__).with_name('318_asu_fish_size_spatial_use.py'));m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
O=Path('asu_raw_length');O.mkdir(exist_ok=True)
PIN={'count':'d406eac0a2782e48eaf3907a9bbe6aeb92b89e89e2b6e82fec0508d8b3695e64','canopy':'4ed1e4cc2909e514500fccd8a9a82f10a2d10b6d481dace2abaf70c733939bab'}
def description():
    out={}
    for host in ('www.bco-dmo.org','doi-demo.bco-dmo.org'):
        u='https://'+host+'/dataset/891779/description'
        try:
            doc=m.get(u).decode('utf-8','replace')
            s=html.unescape(re.sub('<[^>]+>',' ',doc));s=' '.join(s.split())
            # only published variable/method descriptions, not field records or observer values
            out={'url':u,'snippets':{k:[s[max(0,x.start()-30):x.start()+210] for x in list(re.finditer(re.escape(k),s,re.I))[:4]] for k in ('L_cm','FrameSample','MaxN','Frames_sampled','fish length','fish lengths','10 randomly selected frames')}}
            if out['snippets']['L_cm']:return out
        except Exception as e:out={'url':u,'error':repr(e)}
    return out
def day(s):
    s=s.strip()
    for f in ('%Y-%m-%d','%m/%d/%Y','%m/%d/%y','%d-%b-%Y'):
        try:return D.datetime.strptime(s,f).date().isoformat()
        except ValueError:pass
    return None
def cls(s):
    a=re.sub(r'[^a-z]','',s.lower())
    return {'lp':'LP','largestpatch':'LP','largepatch':'LP','np':'NP','nearpatch':'NP','ip':'IP','interpatch':'IP'}.get(a)
def main():
    a,sm=m.src('count');assert sm['sha256']==PIN['count']
    h,hm=m.src('canopy');assert hm['sha256']==PIN['canopy']
    height,ha=m.canopy(h)
    need={'Site_ID','Per_cov','Frag','MaxN','Frames_sampled','Frame','FrameSample','L_cm','Time','Date','Month','Class','Reader'}
    assert need<=set(a[0])
    audit=C.Counter();meta=C.defaultdict(set);frames=C.defaultdict(list);sample_base=C.defaultdict(list)
    for r in a:
        site=r['Site_ID'].strip();d=day(r['Date']);mon=m.month(r['Month']);cl=cls(r['Class']);rd=r['Reader'].strip();t=r['Time'].strip()
        fr=r['Frame'].strip();fs=r['FrameSample'].strip()
        if not (site and d and cl and rd and fr and fs and t) or mon not in ('July','September'):
            audit['invalid_or_outside_metadata']+=1;continue
        if m.month(d)!=mon:audit['date_month_disagreement']+=1;continue
        c,g=m.fnum(r['Per_cov']),m.fnum(r['Frag'])
        if c is None or g is None:audit['missing_treatment']+=1;continue
        key=site,d,cl,rd,t
        frames[key+(fr,fs)].append(r)
        meta[key].add((mon,c,g));sample_base[(site,d,cl,rd)].append((t,fr,fs))
    relations=C.Counter();sizes=C.Counter();lcounts=C.Counter();nvalues=C.Counter();examples=[];rec=C.defaultdict(list)
    for k,z in frames.items():
        vals=[m.fnum(r['L_cm']) for r in z];pos=[x for x in vals if x is not None and x>0];counts={m.fnum(r['MaxN']) for r in z}
        sizes[len(z)]+=1;lcounts[len(pos)]+=1
        audit['raw_length_missing']+=sum(x is None for x in vals);audit['raw_length_nonpositive']+=sum(x is not None and x<=0 for x in vals)
        if len(counts)==1 and None not in counts:
            n=next(iter(counts));nvalues[str(n)]+=1
            if n==len(pos):relations['constant_MaxN_equals_positive_length_count']+=1
            elif n==len(z):relations['constant_MaxN_equals_row_count']+=1
            elif n==0 and not pos:relations['explicit_zero_frame']+=1
            else:relations['constant_MaxN_other']+=1
        else:relations['MaxN_not_constant_or_missing']+=1
        if len(examples)<10:examples.append({'class':k[2],'frame':k[-2],'frame_sample':k[-1],'rows':len(z),'positive_length_rows':len(pos),'MaxN_values':sorted(str(x) for x in counts),'Frames_sampled_values':sorted({r['Frames_sampled'] for r in z})})
        # Positive L_cm field is direct recorded length. Average all positive values,
        # without deduplicating equal-length fish. Retain only constant valid MaxN frames
        # whose complete positive length measurements reconcile to the stated count.
        if len(counts)==1 and None not in counts and pos and next(iter(counts))==len(pos)==len(z):
            rec[k[:5]].append((k[-2],k[-1],m.mean(pos)))
    audit['eligible_metadata_frames']=len(frames)
    audit['candidate_recordings']=len(meta)
    # Time is only used as recording separator when frame mapping is unique and <=10.
    # If it is per-frame rather than per-recording, these gates will stop rather than pool.
    out={'sources':{'count':sm,'canopy':hm},'provider_metadata':description(),
         'audit':dict(audit),'frame_row_hist':dict(sizes),'positive_lengths_per_frame_hist':dict(lcounts),'MaxN_relation':dict(relations),
         'frame_examples_without_outcomes':examples,'recording_time_counts':dict(C.Counter(len({x[0] for x in z}) for z in sample_base.values())),
         'height_audit':ha,'panels':{}}
    for kmin in (3,5):
        g=C.defaultdict(list);q=C.Counter();treat={}
        for key,z in rec.items():
            site,d,cl,reader,t=key
            if len(meta[key])!=1:q['conflicting_treatment']+=1;continue
            if len(z)<kmin:q['too_few_complete_positive_frames']+=1;continue
            if len(z)>10 or len({x[0] for x in z})!=len(z) or len({x[1] for x in z})!=len(z):q['ambiguous_frame_mapping']+=1;continue
            mon,c,f=next(iter(meta[key]));treat[site,mon]=(c,f)
            g[site,d,mon,cl,reader].append(m.mean([x[2] for x in z]));q['valid_recordings']+=1
        for same in (True,False):
            b=C.defaultdict(list)
            for (s,d,mon,cl,rd),v in g.items():b[s,d if same else mon,mon,cl,rd].append(m.mean(v))
            for mon in ('July','September'):
                for mat in ('NP','IP'):
                    led=C.defaultdict(list)
                    for s,k,mm,cl,rd in sorted(b):
                        if mm!=mon or cl!='LP' or (s,k,mm,mat,rd) not in b:continue
                        lp=m.mean(b[s,k,mm,cl,rd]);vv=m.mean(b[s,k,mm,mat,rd])
                        led[s].append((lp,vv))
                    rows=[]
                    for s,v in sorted(led.items()):
                        a=m.mean([x[0] for x in v]);c=m.mean([x[1] for x in v]);cv,fr=treat[s,mon]
                        rows.append({'site':s,'month':mon,'LP':a,'matrix':c,'difference':a-c,'cover':cv,'percolation':fr,'reader_date_contrasts':len(v)})
                    out['panels'][str((kmin,same,mon,mat))]={'size_contrast_cm':m.summarize(rows),'canopy_association':m.regression(rows,height),'support_audit':dict(q),'landscape_rows':rows}
    out['status']='EXECUTED_CONDITIONAL_AUDIT'
    out['limits']=['All recorded positive lengths averaged within exact frame when constant MaxN equals number of raw measured length rows, no deduplication or inferred fish identities. This is a conservative reconciliation diagnostic; the provider field definitions must support it before ecological interpretation.','Same site/date/reader or month sensitivity, both observed fish-positive; not unique fish, causal habitat preference, or direct pore-space constraint. No count effect estimated.']
    (O/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('RAW_ASU_JSON '+json.dumps(out,allow_nan=False),flush=True)
if __name__=='__main__':main()
