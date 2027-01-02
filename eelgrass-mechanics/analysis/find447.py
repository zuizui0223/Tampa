import json,re,urllib.request as u,concurrent.futures as cf
root='https://www.ncei.noaa.gov/data/oceans/ndbc/hfradar/'
urls=[root,root+'rtv/',root+'rtv/2020/',root+'rtv/2020/06/', 'https://boonproducts.ucdavis.edu/hf_radar.html?tab=hfrdata','https://erddap.dataexplorer.oceanobservatories.org/erddap/search/index.csv?page=1&itemsPerPage=100&searchFor=ce02shsm','https://upwell.pfeg.noaa.gov/erddap/griddap/ucsdHfrW6.das','https://www.ncei.noaa.gov/thredds-ocean/catalog/ndbc/hfradar/catalog.xml','https://thredds.cencoos.org/thredds/catalog.xml']
urls += [f'https://www.ndbc.noaa.gov/data/historical/adcp/{s}a{y}.txt.gz' for s in [46026,46014,46050,46027,46029,46022,46042,46012,46041,46005] for y in [2019,2020,2021]]
def fetch(url):
 try:
  with u.urlopen(url,timeout=15) as h:
   if url.endswith('gz'):return [url.split('/')[-1],h.status]
   x=h.read(3000000).decode(errors='replace')
   if url.endswith('.das'):r=re.findall('.*time_coverage.*',x)
   elif 'csv' in url:r=re.findall('ooi-ce02shsm-[a-z0-9-]*vel[a-z0-9-]*',x)
   else:r=re.findall('href="([^"]*)"',x)
   return [url,list(dict.fromkeys(r))[:22]]
 except Exception as e:return [url,str(e)]
with cf.ThreadPoolExecutor(5) as p:
 for z in p.map(fetch,urls):
  if not('gz' in z[0] and '404' in str(z[1])):print('A447',json.dumps(z)[:3500])
