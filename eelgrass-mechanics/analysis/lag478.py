from pathlib import Path
exec(Path('analysis/biotic476.py').read_text().split('def local')[0].replace('R476','R478'))
f['year']=pd.to_datetime(f.date).dt.year
f['grazing']=f.num*f.feeding
f['five']=f.num*f.feeding.notna()
f['al']=f.num*f.taxon.eq('Ampithoe lacertosa')
f['rest']=f.num-f.al
f['size']=f.num*f.taxon.map(trait.best_dry_mg)
f['other5']=f.grazing*(f.taxon!='Ampithoe lacertosa')
f['pod']=f.num-f.five
cols=['num','five','grazing','size','al','rest','other5','pod']
for level,by in [('tide',['region','site','tide']),('site',['region','site'])]:
 z=f.groupby(by+['year','id'])[cols+['H','epi','macro','blade','density']].agg({**{k:'sum' for k in cols},**{k:'mean' for k in ['H','epi','macro','blade','density']}}).reset_index()
 z=z.groupby(by+['year'])[cols+['H','epi','macro','blade','density']].mean().reset_index()
 z[cols]=np.log1p(z[cols])
 a=z.copy();a.year+=1
 p=a.merge(z,on=by+['year'],suffixes=('0','1'),validate='1:1')
 emit(level,len(p),p.site.nunique(),p.groupby('region').size().to_dict())
 for c in cols:
  for x,y in [(c,'epi'),('epi',c)]:
   for adj in [0,1]:
    X=std(p[[x+'0',y+'0']+(['H0','macro0','blade0','density0'] if adj else [])])
    y1=std(p[y+'1'])
    block=pd.get_dummies(p.region+p.year.astype(str),dtype=float).values
    D=np.column_stack([block,X])
    def fit(m):
     B=D[m];b=y1[m]
     return np.linalg.lstsq(B,b,rcond=1e-8)[0][block.shape[1]]
    k=fit(np.ones(len(p),bool))
    loo=[fit(p.site!=s) for s in p.site.unique()]
    emit(level,x,y,adj,round(k,5),round(min(loo),5),round(max(loo),5),[round(fit(p.region!=r),5) for r in ['BB','SD','WA']])
# SD only, where Podocerus was recorded
 if level=='tide':
  sd=p[p.region=='SD']
  for name in ['pod','five','num']:
   for adj in [0,1]:
    X=std(sd[['epi0',name+'0']+(['H0','macro0','blade0','density0'] if adj else [])])
    Y=std(sd[name+'1'])
    D=np.column_stack([X,np.ones(len(sd)),sd.year==2021])
    def slope(m):return float(np.linalg.lstsq(D[m],Y[m],rcond=1e-8)[0][0])
    emit('sd',name,adj,len(sd),sd.site.nunique(),slope(np.ones(len(sd),bool)),[slope(sd.site!=s) for s in sd.site.unique()])
