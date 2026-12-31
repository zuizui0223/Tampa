exec(open('analysis/history535.py').read().split("emit('km'")[0].replace('R535','R545'))
h=np.load('time507.npz')
ra=pd.read_csv('results/raft545.csv')
R=np.array([j in set(ra.taxon) for j in sp])
for i,j in enumerate(sp):
 if R[i] or f[i]:emit('sp',j,int(R[i]),int(f[i]),int((C[:,i]==0).sum()),a.index[(C[:,i]==0)&(D[:,i]>0)].tolist())
for i,name in enumerate(a.index):
 mask=np.array([x.startswith(name+'.') for x in h['ids']])
 r=(reg==reg[i])&(np.arange(len(reg))!=i)
 for j in np.where(f&(C[i]==0)&(D[i]>0))[0]:
  emit('case',name,sp[j],int(D[i,j]),int(C[r,j].sum()),[str(x) for x in h['ids'][mask]])
emit('h',sorted(set('.'.join(x.split('.')[:2]) for x in h['ids'])))
