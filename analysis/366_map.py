"""Run after 366_switch.py in the same working directory."""
exec(open('analysis/366_switch.py').read())
palette=dict(substitution='#007e79',complement='#df8026',amplification='#a23a67',excluded='#e4e7eb',both_fail='#24384b',flex_only='#7dc2bc',strong_sufficient='#b49969',low_load='#faf7ec')
s=['<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="796" viewBox="0 0 1040 796"><rect width="1040" height="796" fill="white"/><g font-family="sans-serif" fill="#203446">']
def text(x,y,msg,size=15,bold=400):
 s.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{bold}">{msg}</text>')
def box(x,y,w,h,c):
 s.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{c}"/>')
text(36,40,'When does blade motion offset a weak grip?',27,650)
text(36,68,'Simulated peak drag at the tip of a 15 cm blade   /   Grip limits 0.05 and 0.10 mN   /   Area 10 mm²',16)
for i,(k,c) in enumerate(palette.items()):
 x=36+247*(i%4);y=103+30*(i//4)
 box(x,y-14,19,16,c);text(x+26,y,['Substitution','Both required','Drag rises >10%','Excluded','Neither grip holds','Motion alone sufficient','Strong grip sufficient','Low load on fixed blade'][i],14)
text(36,170,'Flexural rigidity EI (N m²)',15,600)
for i,T in enumerate([1.1,2,4,5]):
 x=90+(i%2)*495;y=212+(i//2)*258
 text(x,y-12,f'{T} s wave period',16,600)
 df=a[a['T']==T].pivot(index='EI',columns='U',values='state').sort_index(ascending=False)
 for j,vals in enumerate(df.values):
  start=0
  for h in range(1,39):
   if h==38 or vals[h]!=vals[start]:
    box(x+11*start,y+5*j,11*(h-start),5,palette[vals[start]])
    start=h
 for j,l in enumerate('⁴⁵⁶⁷⁸'):text(x-42,y+7+50*j,'10⁻'+l,14)
 for v in [5,10,15,20,25,30,35,40]:text(x+(v-3)*11-2,y+223,v,13)
text(360,734,'Orbital speed amplitude (cm/s)',17,600)
text(36,768,'Conditional predictions only. Increased drag can remain below either grip limit. Grey includes non-periodic or overturned blades.',14)
open('map366.svg','w').write(''.join(s)+'</g></svg>')
