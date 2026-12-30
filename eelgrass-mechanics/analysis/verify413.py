from pathlib import Path
exec(Path('analysis/grid411.py').read_text().rsplit('part=int(sys.argv',1)[0])
edges=pd.concat([pd.read_csv(f'results412_flips{a}.csv').assign(axis=a) for a in [1,3]])
cases=sorted({(row.i,j,k) for row in edges.itertuples() for j in [row.start,row.end] for k in [.5,2]})
for N,cy,mo in [(1200,12,7),(1200,20,8)]:
 src=Path('analysis/run410.py').read_text()
 src='def solve(task):'+src.split('def solve(task):')[1].split('part=int(sys.argv')[0]
 exec(src.replace('[600,1200,2400]',f'[{N},2400]').replace('7,N,12,3,on',f'{mo},N,{cy},3,on'))
 with ThreadPoolExecutor(3) as ex:res=dict(zip(cases,ex.map(solve,cases)))
 def values(i,j):
  soft,stiff=[res[i,j,k] for k in [.5,2]]
  z=(soft[0]-stiff[0]).mean(axis=(1,2,3))*100
  return [z[5],z[0],z[1]-z[0],z[2]-z[1],z[5]-z[2],max(soft[2][:,2].max(),stiff[2][:,2].max())]
 for row in edges.itertuples():
  assert row.region==aa.iloc[row.i].region
  a,b=values(row.i,row.start),values(row.i,row.end)
  print('V413',json.dumps([mo,row.axis,row.i,row.region,row.start,row.end,row.Ca1,row.R1,row.Ca2,row.R2,row.gain1,row.gain2,a,b]))
