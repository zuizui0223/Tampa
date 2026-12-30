from pathlib import Path
s=Path('analysis/385_feed.py').read_text()
# Hold the body plan at the penantis reference, vary only length
s=s.replace('traits=np.array([stations(d) for d in db])','traits=np.array([stations(db[1])]*2)')
exec(s.split('U=[')[0])
blade=pd.DataFrame(dict(plant=[1]*3,width=blade.width.median(),thickness=blade.thickness.median(),EI=blade.EI.quantile([.25,.5,.75]).values))
jobs=list(itertools.product(range(3),[.025,.05,.075,.1,.125,.15,.175,.2],[1.1,1.5,2.]))
with ThreadPoolExecutor(3) as pool:rows=[r for block in pool.map(calc,jobs) for r in block]
a=pd.DataFrame(rows,columns='key plant EI U T mm grip up tilt rear front Jup Jtilt Jrear Jfront free'.split())
a['boundary']=a.Jup/a.front.replace(0,np.nan)
a['boundary45']=a.Jtilt/a.front.replace(0,np.nan)
a.to_csv('factor386.csv',index=False)
print('VALID386',len(a)//6,len(jobs))
for (key,t,l,g),z in a.groupby(['key','T','mm','grip']):
 print('GRID386',json.dumps([int(key),t,l,g,json.loads(z[['U','boundary','boundary45','free','Jup','front','up']].round(6).to_json(orient='values'))]))
