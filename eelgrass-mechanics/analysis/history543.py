exec(open('analysis/history535.py').read().split("emit('km'")[0].replace('R535','R543'))
import fitz,requests,re,concurrent.futures as cf
urls=['https://epic.awi.de/id/eprint/11613/1/Thi2005a.pdf','https://www.vliz.be/imisdocs/publications/300308.pdf','https://sbbotanicgarden.org/wp-content/uploads/2022/08/Bushing__1994-Kelp_rafting-for-dispersal.pdf']
def extract(url):
 try:
  pdf=fitz.open(stream=requests.get(url,timeout=55).content,filetype='pdf')
  emit('pages',url,len(pdf))
  for i,page in enumerate(pdf):
   t=' '.join(page.get_text().split())
   for j in sp:
    m=re.search(j.split()[1]+r'\b',t,re.I)
    if m:emit('hit',urls.index(url),i+1,j,t[max(0,m.start()-45):m.end()+75])
 except Exception as e:emit('error',str(e)[:100])
with cf.ThreadPoolExecutor(3) as ex:list(ex.map(extract,urls))
h=np.load('time507.npz')
emit('h',h['names'].tolist(),h['t'].shape,h['ids'][:2].tolist())
emit('fields',d.filter(regex='(Length|Width|transect|Density)').columns.tolist())
for r in sorted(set(reg)):
 b=d[d.Region1==r];emit('data',r,b.all11.count(),b[['LongestBladeWidthMean1','LongestBladeLengthMean1','DensityShootsMean1']].median().tolist(),int((((C==0)&(D>0))[:,f])[reg==r].sum()))
