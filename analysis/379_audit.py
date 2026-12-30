from concurrent.futures import ThreadPoolExecutor
import urllib.request as url,xml.etree.ElementTree as ET, re, json,time
ids='12675779 13184632 12547430 7881717 4829802 12514449 9836645 13598491'.split()
def scan(i):
 for fmt in ['https://www.ebi.ac.uk/europepmc/webservices/rest/PMC'+i+'/fullTextXML','https://www.ncbi.nlm.nih.gov/research/bionlp/RESTful/pmcoa.cgi/BioC_xml/PMC'+i+'/unicode']:
  try:
   xml=ET.fromstring(url.urlopen(fmt,timeout=30).read())
   data=[]
   for node in xml.findall('.//body//p')+xml.findall('.//body//tr')+xml.findall('.//passage/text'):
    t=' '.join(''.join(node.itertext()).split())
    if not re.search('grip|clinging|attach|clasp|claw|grasp|dactyl|per[ae]i?opod|gnathopod|dislodg|detach',t,re.I) and 'BioC' not in fmt:continue
    for m in re.finditer(r'\b(?:[0-9.]+\s*(?:mN|[µμu]N|newtons?|N)\b|clasping force|gape)',t):
     data.append(t[max(0,m.start()-57):m.end()+60])
   if data:return [i,data[:5]]
  except Exception as e:print(i,str(e))
 return [i,[]]
with ThreadPoolExecutor(4) as ex:
 for x in ex.map(scan,ids):print('CHECK379',json.dumps(x,ensure_ascii=False))
