from pathlib import Path
exec(Path('analysis/drivers436.py').read_text().split('with m.ThreadPoolExecutor')[0])
cases.clear()
for i,k in [(6,62),(65,37)]:
 for j in np.flatnonzero(m.valid[i]):
  add('history',i,int(j),k,m.U[i,j],m.period[i,j])
with m.ThreadPoolExecutor(3) as pool:
 for row in pool.map(run,cases[int(m.sys.argv[1])::16]):
  print('D437',json.dumps(row,allow_nan=False),flush=True)
