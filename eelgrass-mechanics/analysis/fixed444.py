from seasons439 import *
part=int(sys.argv[1])
jobs=[z for i in range(178) for z in draw(i) if season[z[1]]!=2]
def fixed(z):
 i,h,b,n=z
 return [i,h,n,str(m.aa.iloc[i].region),run(i,h,1)[0]]
with ThreadPoolExecutor(3) as ex:out=list(ex.map(fixed,jobs[part::24]))
for reg in ['BB','OR','WA','SD']:
 t=[r for r in out if r[3]==reg]
 print('F444',json.dumps([part,reg,len(t),sum(r[2] for r in t),sum(r[2] for r in t if r[-1]==1),sum(r[2] for r in t if r[-1]<0),sum(r[-1]==1 for r in t)]))
json.dump(out,open(f'fixed444_{part}.json','w'))
