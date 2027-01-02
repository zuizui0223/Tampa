from pathlib import Path
# Same constrained path, add one velocity component at a time before the phase contrast.
s=Path('analysis/run410.py').read_text().split('part=int(sys.argv')[0]
code=Path('analysis/trace410.cpp').read_text().replace('double z[404],aligned','double z[404],hor[404],vert[404],aligned')
old='    aligned[h]+=(a[j]-hypot(a[j],b[j]))*x+b[j]*y;'
assert old in code
code=code.replace(old,old+"""
    z[h]-=hypot(a[j],b[j])*x;
    for(int r=0;r<4;r++)hor[h+r]=vert[h+r]=z[h+r];
    hor[h]=vert[h]=aligned[h];
    vert[h+1]=k[h+1];""").replace('i==1?aligned:k','i==1?hor:vert')
exec(s.replace("Path('analysis/trace410.cpp').read_text()","code").replace('free=calc(0) if bed[2][3]>0 else bed','free=bed'))
part=int(sys.argv[1])
tasks=[(i,j,k) for i in range(part,178,8) for j in range(4) for k in [.5,2]]
with ThreadPoolExecutor(3) as ex:res=list(ex.map(solve,tasks))
arr=np.stack([v[0][:3] for v in res]).reshape(-1,4,2,3,6,2,6)
held=(arr**freq[part::8,:,None,None,None,None,None]).prod(1).mean(axis=(3,4,5))
for i,z in zip(range(part,178,8),held):
 print('H414',json.dumps([i,aa.iloc[i].region,z.tolist()]))
