import numpy as np,json
h=np.load('pair566.npz')
i=np.arange(178)
reg=h['region']
o=h['order']
feed=[0,1,3,10]
gap=h['density']**(-.5)
def emit(*x):print('R567',json.dumps(x,default=lambda v:v.item(),allow_nan=False))
def flow(s,n=512):
 a=np.arange(n)*2*np.pi/n
 return h['u'][:,:,None]*[1,1,1.5,1.5][s//3]*(np.sin(a)-.2*np.cos(2*a))/np.sqrt(1.04)+[0,.04,0,.04][s//3]
def cross(v,c,k=1,f=.585,excess=False):
 c=np.broadcast_to(c,h['u'].shape)
 # forward travel above threshold in one period
 x=np.where(v>=c[:,:,None],v-c[:,:,None]*excess,0).mean(2)*f*h['p']
 b=(v.max(2)>=c)&(x>=gap[:,None]*k)
 z=b[i[:,None],o]
 return np.where(z.any(1),z.argmax(1),140)
def animal(s,fixed=False):
 r=h['ratio'][s].reshape(178,4,36,11)[:,:,:,feed]
 assert np.isfinite(r).all() and r.min()>=0 and r.max()<=1
 a=r[i[:,None],o]
 if fixed:np.minimum.accumulate(a,axis=1,out=a)
 else:np.cumprod(a,axis=1,out=a)
 return np.concatenate([np.ones((178,1,4)),a.mean(2)],1)
def paired(a,t):
 pre=a[i,t]
 post=a[i,np.minimum(t+1,140)]
 hit=(t<140)[:,None]
 m=np.stack([post*hit,1-pre,(pre-post)*hit,post*~hit],2)
 assert np.allclose(m.sum(2),1) and m.min()>-1e-10
 total=a[:,1:].sum(1)
 tail=total-np.cumsum(a,axis=1)[i,np.minimum(t+1,140)]+1
 assert (tail>=-1e-9).all()
 return m,total,np.maximum(tail,0)
def report(a,t,ix,*label):
 m,b,y=paired(a,t)
 emit(*label,int(ix.sum()),int((t[ix]<140).sum()),m[ix].mean((0,1)).round(5).tolist(),round(y[ix].sum()/b[ix].sum(),5),int((y[ix]>.5*b[ix]).sum()))
if __name__=='__main__':
 for s in range(12):
  v=flow(s)
  for fixed in [False,True]:
   a=animal(s,fixed)
   for c in [.02,.03,.07,.09,.1,.2]:
    t=cross(v,c)
    report(a,t,i>=0,s,fixed,c,'all')
    if c==.1:
     report(a,t,h['clean'][s],s,fixed,c,'clean')
     for g in np.unique(reg):report(a,t,reg==g,s,fixed,c,g)
     emit('species',s,fixed,paired(a,t)[0].mean(0).round(5).tolist())
     for k,f,e in [(0,.585,False),(.5,.67,False),(2,.5,False),(1,.585,True)]:
      report(a,cross(v,c,k,f,e),i>=0,s,fixed,c,[k,f,e])
