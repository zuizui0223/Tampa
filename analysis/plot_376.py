import numpy as np,pandas as pd
from pathlib import Path
a=pd.read_csv('phase376.csv')
b=pd.read_csv('area376.csv')
s=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 960 670" width="960" height="670"><rect width="960" height="670" fill="#fbfcfa"/><g fill="#163148" font-family="Arial,sans-serif">']
def txt(x,y,t,size=15,anchor='start'):
 s.append(f'<text x="{x}" y="{y}" font-size="{size}" text-anchor="{anchor}">{t}</text>')
def curve(x,y,c,w=3):
 pts=' '.join(f'{i:.2f},{j:.2f}' for i,j in zip(x,y))
 s.append(f'<polyline points="{pts}" fill="none" stroke="{c}" stroke-width="{w}"/>')
txt(42,41,'Blade motion and mechanical access along a 15 cm blade',25)
txt(42,68,'296 retained scenarios   /   first harmonic of horizontal blade velocity   /   median profiles',16)
teal='#00796b';red='#c85b33';line='#d3dee3'
for j,(name,y,lo,hi,ref) in enumerate([('A    Blade / water amplitude',a.ratio,0,1.6,1),('B    Phase lag (degrees)',a.lag,-60,30,0)]):
 x=70+460*j
 txt(x,110,name,18)
 for t in np.linspace(lo,hi,5 if not j else 4):
  h=295-165*(t-lo)/(hi-lo)
  curve([x,x+370],[h,h],line,1);txt(x-9,h+5,f'{t:g}',13,'end')
 curve([x,x+370],[295-165*(ref-lo)/(hi-lo)]*2,'#92a6b0',1.7)
 curve([x+277.5]*2,[130,295],red,1.3)
 curve(x+3.7*np.arange(1,101),295-165*(y.values[1:]-lo)/(hi-lo),teal)
 for t in [0,25,50,75,100]:txt(x+3.7*t,318,str(t)+'%',13,'middle')
 txt(x+185,342,'Position from blade base',14,'middle')
txt(70,389,'C    Fraction of one blade face meeting load and footprint limits',18)
for t in [0,25,50,75,100]:
 y=596-1.8*t
 curve([70,640],[y,y],line,1);txt(60,y+4,str(t)+'%',13,'end')
h=b[(b.name=='standard')&(b.angle==0)]
for j,(case,metric,c,title) in enumerate([('base','force_only','#8296a7','Force only'),('base','combined',red,'Force + torque'),('square','combined',teal,'Both, grip scales as length²')]):
 g=h[h.case==case]
 x=70+(g.mm-3)*570/17
 curve(x,596-180*g[metric],c)
 for xx,yy in zip(x,596-180*g[metric]):s.append(f'<circle cx="{xx}" cy="{yy}" r="3.4" fill="{c}"/>')
 curve([670,697],[448+j*32]*2,c);txt(705,453+j*32,title,14)
for t in g.mm:txt(70+(t-3)*570/17,619,f'{t:g}',13,'middle')
txt(355,646,'Body length (mm), parallel posture',15,'middle')
txt(670,558,'Reference grip 0.05 mN at 10 mm',14)
txt(670,582,'Equal scenario weights',14)
txt(670,606,'Model predictions only',14)
Path('mechanics376.svg').write_text(''.join(s)+'</g></svg>')
