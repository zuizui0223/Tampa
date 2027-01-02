"""Check the v637 manuscript sources, counts and principal numerical claims."""
import argparse
import json
import re
from pathlib import Path
from xml.etree import ElementTree as ET
import numpy as np

p=Path('paper');r=Path('results')
def load(n):return json.loads((r/n).read_text())
def close(a,b,tol=1e-6):assert np.allclose(a,b,atol=tol,rtol=0),(a,b)
s=load('size632.json')
d=next(v for v in s['deltas'] if v['subset']=='all' and v['metric']=='cumulative' and v['forcing']==1)
vals=[x['adjusted_gain'] for x in d['quarters']]
u=load('interaction634/size_uncertainty634.json')
assert u['n_boot']==4000 and u['assay_clusters']==38 and u['complete_n']==664
def size(sub,f):return next(v for v in u['records'] if v['subset']==sub and v['forcing']==f)
a=size('all',1);c=size('clean',1);n=size('clean',0)
close(a['point_adjusted'],vals)
assert round(vals[-1]/vals[0],2)==1.69
close(a['joint']['ratio_q4_q1_positive_denominator'][::2],[1.3899026225572224,2.06878630185758])
close(c['joint']['ratio_q4_q1_positive_denominator'][::2],[1.4602883023701938,2.1939982532259052])
assert a['settings_q4_gt_q1']==32 and c['settings_q4_gt_q1']==22 and n['settings_q4_gt_q1']==2
assert a['settings_both_positive']==34 and c['settings_both_positive']==22
assert max(n['point_adjusted'])<.001
d=load('interaction634/diet_summary634.json')
assert d['n_permutations']==50000
def role(sub,f):return next(v for v in d['records'] if v['subset']==sub and v['forcing']==f)
a=role('all',3);close(a['observed'],[6.4628382382575085,6.415778146735182])
assert a['species_positive']==11 and all(role('all',f)['species_positive']==11 for f in range(4))
close([a['exact_min']['difference'],a['exact_max']['difference']],[-1.1230614475413914,1.3029281230956347])
close(a['permutation_near_parity_1pp'],.9732)
close(a['assumption_exact_difference_extrema_range'],[-9.909108242150099,7.069402573672846])
close(role('OR',2)['observed'],[-.17511514571726688,.29809558981787976])
# Every setting value is sourced from v634's per-setting CSV, not new assumptions.
import csv
rows=[x for x in csv.DictReader((r/'interaction634/diet_settings634.csv').open()) if x['subset']=='all' and int(x['forcing'])==3]
assert len(rows)==36
assert sum(max(abs(float(x['exact_diff_min'])),abs(float(x['exact_diff_max'])))>2 for x in rows)==34
assert sum(float(x['perm_opposite_sign'])>0 for x in rows)==5
f=load('interaction_framework633.json')['strong_forcing']
close([f['common_pp'],f['selective_pp']],[6.43931,.02353])
m=(p/'manuscript_interaction.md').read_text()
abstract=m.split('## Abstract\n',1)[1].split('## Introduction',1)[0]
body=m.split('## Introduction',1)[1].split('## References',1)[0]
main_body=' '.join(par for par in body.split('\n\n') if not par.startswith(('![Figure','**Figure')))
assert len(abstract.split())<=150 and len(main_body.split())<=3800,(len(abstract.split()),len(main_body.split()))
assert m.startswith('# The mechanics of living habitats can amplify opposing trophic interactions')
assert len(m.split('Running title: ')[1].split('\n')[0])<45
assert re.findall(r'^### R([1-9])\.',m,re.M)==['1','2','3']
assert re.findall(r'!\[Figure ([1-5])\]',m)==list('12345')
assert re.findall(r'^\*\*Figure ([1-5])\.',m,re.M)==list('12345')
for label in ('local consumer loading','velocity distribution','1.69','21.6%','tidal zone','strong forcing','macroalgae'):
 assert label.lower() in m.lower(),label
for i in ('1','2','3','4','5','S9','S10'):
 ET.parse(p/f'interaction_fig{i}.svg')
 assert (p/f'interaction_fig{i}.png').stat().st_size>1000
si=(p/'supplement_interaction.md').read_text()
assert '![Figure S9](interaction_figS9.svg)' in si and '![Figure S10](interaction_figS10.svg)' in si
# Numerical evidence relocated from the previous main text, not deleted.
for claim in ('32.64','61.03','17.17','52.72','52.37','163/178','+32.94','+32.65','4.54','4.17','6.4628','6.4158','50.78%','44.32%','50.84%','44.42%','97.32%','−9.909','+7.069','Thirty-four settings','five contain sampled opposite-sign pairs','−0.175/+0.298','−2.780/−2.510','0.784','0.882','0.0103','+0.348','+13.87','+0.256','19.58','+0.170','−0.548','−0.033','1.69 [1.39,2.07]','1.78 [1.46,2.19]','0.000772','0.000018','83.31','96.17','83.13','5.51% [4.03, 7.43]','7.69/3.80%','36.7%'):
 assert claim in si,claim
# Main story exactly three results and sequential figures.
res=m.split('## Results',1)[1].split('## Discussion',1)[0]
sections=re.split(r'^### R[1-3]\. ',res,flags=re.M)[1:]
assert len(sections)==3
assert [re.findall(r'!\[Figure ([1-5])\]',q) for q in sections]==[['2'],['3'],['4','5']]
assert 'control' in (p/'cover_letter637.md').read_text() or 'forcing constant' in (p/'cover_letter637.md').read_text()
assert m.splitlines()[0][2:] in (p/'cover_letter637.md').read_text()
# Cross-check the strict result using the original v592 archive prose, if present.
if (p/'waves592.md').exists():
 t=(p/'waves592.md').read_text()
 for val in ('17.17','52.72','52.37'):assert val in t,val
# Verify submission files, if exports have been produced.
if (p/'submission/01_Manuscript.docx').exists():
 import zipfile
 for i in ('01_Manuscript','02_Supporting_Information','03_Cover_Letter'):
  with zipfile.ZipFile(p/f'submission/{i}.docx') as z:
   assert z.testzip() is None and 'word/document.xml' in z.namelist()
  assert (p/f'submission/{i}.pdf').read_bytes()[:4]==b'%PDF'
 for i in ('1','2','3','4','5','S9','S10'):
  assert (p/f'submission/figures/Figure_{i}.pdf').read_bytes()[:4]==b'%PDF'
ap=argparse.ArgumentParser();ap.add_argument('--full-links',action='store_true');args=ap.parse_args()
if args.full_links:
 # Run on repository checkout. The local artifact replay contains only selected paths.
 for n in ('manuscript_interaction.md','supplement_interaction.md','interaction_audit632.md','interaction_audit633.md','interaction_audit635.md','submission_ecology_letters633.md','submission_ecology_letters635.md','cover_letter635.md','interaction_audit636.md','submission_ecology_letters636.md','cover_letter636.md','interaction_audit637.md','submission_ecology_letters637.md','cover_letter637.md','submission/README.md'):
  for link in re.findall(r'\]\(([^)]+)\)',(p/n).read_text()):
   if link.startswith(('http','mailto:','#')):continue
   assert ((p/n).parent/link.split('#')[0]).exists(),(n,link)
print(f'Validated three-result narrative, five main figures, S9/S10, v634 gains and uncertainty, and relocated result coverage; abstract {len(abstract.split())} words; body excluding captions {len(main_body.split())} words.')
