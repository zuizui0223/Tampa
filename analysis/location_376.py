import numpy as np,pandas as pd
f=np.load('body376.npz')['F']
p=pd.read_csv('models376.csv')
c=pd.read_csv('data/376/keys.csv')
r=[]
for i,g in p.iterrows():
 ok=(f[:,i,:,0]<=.05)&(f[:,i,:,1]<=.025*g.mm*g.span)
 lever=g.span*g.mm/2
 peak=np.maximum(f[:,i,:,0],f[:,i,:,1]/lever)
 x=np.arange(101)*1.5
 geom=(x>=max(lever,g.mm*g['pivot']*np.cos(np.deg2rad(g.angle))))&(150-x>=max(lever,g.mm*(1-g['pivot'])*np.cos(np.deg2rad(g.angle))))
 peak[:,~geom]=np.inf
 r.append([i,g['name'],g.mm,g.angle,*ok[:,[25,50,75]].mean(0),np.median(peak.argmin(1)),np.mean(peak[:,75]<peak[:,50])])
out=pd.DataFrame(r,columns=['id','model','mm','angle','pass25','pass50','pass75','median_opt','less75'])
out.to_csv('location376.csv',index=False)
print(out.query('angle==0').round(3).to_string(index=False))
