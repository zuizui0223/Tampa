import numpy as np,pandas as pd,json
from pathlib import Path
a,b=[np.load('profiles%d.npz'%m) for m in [5,7]]
q=a['valid']&b['valid']
V=b['P'][q]
assert len(V)==296
R={}
for i,label in [(0,'drag'),(2,'combined')]:
 p=V[:,i]
 R[label]={str(j):dict(ratio_vs_middle=float(np.median(p[:,j]/p[:,50])),better=int((p[:,j]<p[:,50]).sum()),within10=int((p[:,j]<=1.1*p.min(1)).sum()),above=int((p[:,j]>.05).sum())) for j in [50,74,75]}
Path('fixed375.json').write_text(json.dumps(R,indent=2))
s=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 900 490" width="900" height="490"><rect width="900" height="490" fill="white"/><g font-family="Arial,sans-serif" fill="#173246">']
def label(x,y,msg,size=15,anchor='start'):
 s.append(f'<text x="{x}" y="{y}" font-size="{size}" text-anchor="{anchor}">{msg}</text>')
label(40,40,'Where along a moving blade is the peak load lowest?',26)
label(40,70,'Share of 296 model scenarios within 10% of their own minimum at each position',17)
for v in range(0,101,20):
 y=380-v*2.6
 s.append(f'<path d="M80 {y}H840" stroke="#dae4e8"/>')
 label(67,y+5,str(v)+'%',13,'end')
 label(80+7.6*v,405,str(v)+'%',14,'middle')
for j in [50,75]:
 x=80+7.6*j
 s.append(f'<path d="M{x} 120V380" stroke="#758693" stroke-dasharray="5 5"/>')
 label(x,110,str(j)+'%',14,'middle')
for i,color,title,x in [(0,'#05796b','Drag only',100),(2,'#bf5219','Drag + inertia (15 mg)',255)]:
 p=V[:,i]
 values=(p<=1.1*p.min(1)[:,None]).mean(0)
 pts=' '.join(f'{80+7.6*j:.1f},{380-260*v:.2f}' for j,v in enumerate(values))
 s.append(f'<polyline points="{pts}" fill="none" stroke="{color}" stroke-width="3"/><circle cx="{x}" cy="108" r="5" fill="{color}"/>')
 label(x+11,113,title,14)
label(460,437,'Position along the blade from base to tip',17,'middle')
label(40,472,'15 cm blade  /  86 measured leaf records × 8 waves  /  only cases passing both resolution checks',14)
Path('profile375.svg').write_text(''.join(s)+'</g></svg>')
