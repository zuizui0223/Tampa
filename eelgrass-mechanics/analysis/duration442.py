from seasons439 import *
rows=sum((json.load(open(p)) for p in sorted(Path().glob('season439_*.json'))),[])
@lru_cache(None)
def check(i,h):
 if h<0 or h>=len(time) or not np.isfinite(ocean(station(i))[h,0]):return -3
 return run(i,h)[0]
def edge(i,h,step):
 while check(i,h+step)==1:h+=step
 return h,check(i,h+step)
def event(r):
 i,h=r[:2]
 a,left=edge(i,h,-1)
 b,right=edge(i,h,1)
 return [i,str(time[h]),r[4],str(time[a]),str(time[b]),b-a+1,left,right]
events=[r for r in rows if r[6]==1]
with ThreadPoolExecutor(3) as ex:
 for z in ex.map(event,events[int(sys.argv[1])::16]):print('E442',json.dumps(z))
