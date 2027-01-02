"""Produce editable journal manuscript, supplements, and cover letter; render PDFs with LibreOffice.
Run in eelgrass-mechanics. Dependencies: pandoc, python-docx, LibreOffice.
Figures: run figures_interaction.py first.
"""
import re
import shutil
import subprocess
from pathlib import Path
from urllib.parse import quote
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
P=Path('paper')
O=P/'submission'
O.mkdir(exist_ok=True)
M=(P/'manuscript_interaction.md').read_text()
S=(P/'supplement_interaction.md').read_text()
C=(P/'cover_letter637.md').read_text()
A=M.split('## Abstract\n',1)[1].split('## Introduction',1)[0]
B=M.split('## Introduction',1)[1].split('## References',1)[0]
count=lambda x:len(x.split())
body=count(' '.join(p for p in B.split('\n\n') if not p.startswith(('![Figure','**Figure'))))
base='https://github.com/zuizui0223/Tampa/blob/main/'
def links(s):
 def rep(m):
  label, target=m.groups()
  if target.startswith(('http','mailto:','#')):return m.group(0)
  dest=(P/target.split('#')[0]).resolve()
  root=Path.cwd().parent
  rel=dest.relative_to(root).as_posix()
  anchor='#'+target.split('#',1)[1] if '#' in target else ''
  return '['+label+']('+base+quote(rel,safe='/')+anchor+')'
 return re.sub(r'(?<!!)\[([^\]\n]+)\]\(([^)]+)\)',rep,s)
title=M.splitlines()[0].removeprefix('# ')
header,rest=M.split('## Abstract',1)
fieldtext=f"""[Author names and affiliations — to be confirmed]

Correspondence: [name, institutional address and email]

{header.split('\n\n',1)[1].strip()}

Abstract: {count(A)} words; main text: {body} words (including headings and data/code availability, excluding captions and references); 5 main figures.

Funding: [confirm]. Author contributions: [confirm]. Competing interests: [confirm]. Acknowledgments: [confirm].

"""
legends=re.findall(r'^\*\*Figure [1-5]\.\*\*[^\n]*$',M,re.M)
rest=re.sub(r'^!\[Figure [1-5]\].*$\n?|^\*\*Figure [1-5]\.\*\*.*$\n?','',rest,flags=re.M)
man='# '+title+'\n\n'+fieldtext+'## Abstract'+rest+'\n\n## Figure legends\n\n'+'\n\n'.join(legends)+'\n'
# Do not invent archive DOI.
man=man.replace(' A permanent repository accession for the authors’ derived results and code is to be supplied before submission.', '').replace('## Data and code availability','## Data and code availability\n\nPersistent archive accession for this analysis: [insert approved DOI or review link before submission].',1)
# Remove editorial process notes from externally facing SI, while retaining scientific provenance.
S=re.sub(r'^Companion to .*?\n','Companion to “'+title+'”.\n',S,count=1,flags=re.M)
S=re.sub(r'The v633 editorial rationale.*?The \[evidence ledger\]', 'The [evidence ledger]', S,count=1,flags=re.S)
for n in ('S9','S10'):
 S=S.replace(f'![Figure {n}](interaction_fig{n}.svg)',f'![]({(P/f"interaction_fig{n}.png").resolve()})'+'{width=5.9in}')
# Pandoc creates proper tables, live links and italic text.
def export(stem,s,kind):
 out=O/(stem+'.docx')
 subprocess.run(['pandoc','-f','markdown','-t','docx','-o',str(out)],input=links(s),text=True,check=True)
 d=Document(out)
 for sec in d.sections:
  sec.page_width=Inches(8.5);sec.page_height=Inches(11)
  sec.top_margin=sec.bottom_margin=Inches(.85)
  sec.left_margin=sec.right_margin=Inches(1)
  sec.header_distance=sec.footer_distance=Inches(.4)
  if kind=='main':
   line=OxmlElement('w:lnNumType');line.set(qn('w:countBy'),'1');line.set(qn('w:start'),'1');line.set(qn('w:restart'),'continuous');sec._sectPr.append(line)
  if kind!='letter':
   footer=sec.footer.paragraphs[0];footer.alignment=2
   field=OxmlElement('w:fldSimple');field.set(qn('w:instr'),'PAGE');footer._p.append(field)
 normal=d.styles['Normal'];normal.font.name='Times New Roman';normal.font.size=Pt(12 if kind!='si' else 10.5)
 for style in d.styles:
  if style.type==1:
   style.font.name='Times New Roman';style.font.color.rgb=RGBColor.from_string('000000')
   if style.name.startswith('Heading'):
    style.font.size=Pt(16 if style.name=='Heading 1' else 13 if kind!='si' else 12)
    style.font.bold=True
    style.paragraph_format.space_before=Pt(10)
    style.paragraph_format.space_after=Pt(5)
 for para in d.paragraphs:
  if para.style.name in ('Normal','Body Text','First Paragraph','Compact'):
   para.paragraph_format.line_spacing=2 if kind=='main' else 1.15
   para.paragraph_format.space_after=Pt(6)
   for run in para.runs:
    if run.font.size is None:run.font.size=normal.font.size
  if kind=='main' and para.text in ('Abstract','Figure legends'):para.paragraph_format.page_break_before=True
  if kind=='main' and para.text=='Introduction':para.paragraph_format.page_break_before=True
 for tbl in d.tables:
  for row in tbl.rows:
   for cell in row.cells:
    for para in cell.paragraphs:
     para.paragraph_format.line_spacing=1.05
     para.paragraph_format.space_after=Pt(3)
     for run in para.runs:run.font.size=Pt(9)
  if tbl.rows:
   trPr=tbl.rows[0]._tr.get_or_add_trPr();trPr.append(OxmlElement('w:tblHeader'))
 d.core_properties.title=title if kind=='main' else stem.replace('_',' ')
 d.core_properties.author=''
 d.save(out)
 return out
files=[export('01_Manuscript',man,'main'),export('02_Supporting_Information',S,'si'),export('03_Cover_Letter',C,'letter')]
office=shutil.which('libreoffice') or shutil.which('soffice')
if not office:
 for p in ['/opt/codex/runtimes/codex-primary-runtime/dependencies/bin/override/soffice']:
  if Path(p).is_file():office=p;break
assert office,'LibreOffice/soffice is required'
subprocess.run([office,'-env:UserInstallation=file:///tmp/interaction637-lo','--headless','--convert-to','pdf','--outdir',str(O),*map(str,files)],check=True)
for f in files:assert f.with_suffix('.pdf').stat().st_size>1000
print('Submission exports complete:',count(A),'abstract words;',body,'main text words.')
