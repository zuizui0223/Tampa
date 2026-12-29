"""Independent clearing/settlement observations and how quickly a hypothetical pulse becomes unobservable."""
import csv,json,math
from pathlib import Path
f=list(csv.DictReader(open('data/368/florida.csv')))
fl=[(float(x['day']),(613-float(x['y_px']))*100/109) for x in f]
pk=max(fl,key=lambda a:a[1])
r=json.load(open('event368.json'))
ages={}
for x in csv.DictReader(open('audit368.csv')):
 if x['event_end']:ages[x['site'],x['date']]=float(x['age98'])/24
s=dict(florida=fl,peak_day=pk[0],day16_fraction=fl[-1][1]/pk[1],early_days=min(ages.values()),remnant={})
for half in [.5,1,2,4,7]:
 vals=sorted(2**(-age/half) for age in ages.values())
 s['remnant'][str(half)]=dict(median=vals[len(vals)//2],maximum=max(vals))
assert len(ages)==r['support']['98']['events']==9 and len(r['clearing'])==12 and pk[0]==8
print('RECOVERY368',s)
Path('recovery368.json').write_text(json.dumps(s,indent=2)+'\n')
