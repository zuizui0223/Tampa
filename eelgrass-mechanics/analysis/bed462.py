from seasons439 import *
exec('def free(l,w,d,E,u,t,flex,stage):\n task=()\n'+src.replace('cy,3,1,params','cy,3,0,params').replace('stats[0]>=-1.1e-9 and ','')+' return H,D,stats[:13]',scope)
assert 'cy,3,1,params' in src
def calc(r):
 i,h=int(r['index']),int((pd.Timestamp(r["hour_utc"])-pd.Timestamp("2019-01-01",tz="UTC"))/pd.Timedelta(hours=1))
 args=forcing(i,h)
 def model(fun,k):
  H,D,Q=map(np.stack,zip(*(fun(*args,f,k) for f in [.5,2])))
  y=np.concatenate([H[:,:,:2],D.mean(-1)],axis=-1).mean(1)
  return y,[Q[:,0].min(),Q[:,3].max(),Q[:,2].max(),(Q[:,11]/(Q[:,7]+Q[:,12])).max()]
 try:
  yy=[];qq=[]
  for k in [0,1]:
   for fun in [scope['free'],simulate]:
    y,q=model(fun,k);yy.append(y);qq.append(q)
  a=np.array(yy);p=100*(a[:,0]/a[:,1]-1)
  return [i,h,r['region'],r['wave_fine'],qq,p.tolist(),float(abs(a[:2]/a[2:]-1).max())]
 except (AssertionError,ValueError):return [i,h,r['region'],r['wave_fine']]
rows=pd.read_csv('results/refine446.csv').to_dict('records')
part=int(sys.argv[1])
with ThreadPoolExecutor(3) as ex:
 for z in ex.map(calc,rows[part::16]):print('R462',json.dumps(z,allow_nan=False))
