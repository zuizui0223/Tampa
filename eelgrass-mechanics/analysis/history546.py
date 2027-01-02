exec(open('analysis/history535.py').read().split("emit('km'")[0].replace('R535','R546'))
import requests,re,concurrent.futures as cf
baseurl='https://tds.hycom.org/thredds/dodsC/GLBy0.08/expt_93.0/uv3z/'
def req(y,query):
 r=requests.get(baseurl+str(y)+query,timeout=110);r.raise_for_status();return r.text
emit('das',req(2020,'.das')[:2200])
def num(s):return np.fromstring(s.strip(),sep=',')
def fetch(year):
 try:
  raw=req(year,'.ascii?lat,lon,time,depth')
  emit('grid',year,raw[:140])
  def vals(k):return num(re.search(k+r'\[\d+\]\s*\n([^\n]+)',raw)[1])
  y,x,t,z=map(vals,['lat','lon','time','depth'])
  emit('dims',year,len(y),len(x),len(t),z[0],t[0],x[0])
  for r in ['BB','SD','WA','AK','OR','BC']:
   try:
    cy,cx=coords[a.Region1==r].mean()
    ix=np.argmin(abs(x-(cx%360 if x.min()>=0 else cx)));iy=np.argmin(abs(y-cy))
    q=f'[0:96:{len(t)-1}][0][{iy-9}:{iy+9}][{ix-7}:{ix+7}]'
    data=req(year,'.ascii?water_u'+q+',water_v'+q)
    emit('file',year,r,len(data),data[:200])
    open(f'flow546{year}{r}.txt','w').write(data)
   except Exception as e:emit('bad',year,r,str(e)[:140])
 except Exception as e:emit('err',year,str(e)[:160])
with cf.ThreadPoolExecutor(3) as ex:list(ex.map(fetch,[2019,2020,2021]))
