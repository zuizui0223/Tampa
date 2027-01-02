import pandas as pd,numpy as np,json
def emit(*x):print('R560',json.dumps(x,default=lambda x:x.item()))
b=pd.read_excel('obs559.xlsx',sheet_name='Data B')
c=pd.read_excel('obs559.xlsx',sheet_name='Data C')
e=pd.read_excel('obs559.xlsx',sheet_name='Data E')
m=pd.read_excel('obs559.xlsx',sheet_name='Metadata')
emit('meta',m[m.iloc[:,0].astype(str).str.contains('WW|k$|day|retriev|weight')].astype(str).values.tolist()[:22])
emit('b',b.columns.tolist(),b.Species.value_counts().to_dict(),b.Region.nunique(),b[['Region','Site']].drop_duplicates().shape[0])
for name,x in c.groupby('Species'):
 emit('c',name,len(x),x.Region.nunique(),x.Site.nunique(),x[['k','WWperday','MeanTemperature']].describe().to_dict())
emit('crt',e.iloc[:,5].describe().to_dict())
a=pd.read_csv('obs559herbivory.nochoice.csv')
for col in ['mg.wm','mg.wm.corr','No.Choice_Initial_Weight_mg','No.Choice_Amphipod_Size_mm']:
 emit('feed',col,a[col].describe().to_dict(),int((a[col]<0).sum()))
emit('rates',a.iloc[:3].astype(str).values.tolist())
tr=pd.read_csv('results/amphipods356.csv',index_col=0)
emit('traits',tr.dropna(subset=['best_eel','best_epi'])[['best_rate','best_eel','best_epi']].astype(str).to_dict('index'))
p=pd.read_csv('paired524.csv')
d=p[(p.lag==2)].dropna(subset=['mean0','mean1','M0','M1','A0','A1','D0','D1','E0','E1'])
for h in ['all10','all11','av10','al10']:
 t=d.dropna(subset=[h])
 emit('body',h,len(t),t.site1.nunique(),t[h].describe().to_dict(),t.groupby('Region1').size().to_dict(),int((t.M0>0).sum()),int(((t.M0>0)&((t['Ampithoe valida0']+t['Ampithoe lacertosa0'])>0)).sum()))
