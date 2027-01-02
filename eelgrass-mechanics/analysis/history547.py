exec(open('analysis/history535.py').read().split("emit('km'")[0].replace('R535','R547'))
import netCDF4 as nc, requests
for doi in ['931830']:
 r=requests.get('https://doi.pangaea.de/10.1594/PANGAEA.'+doi+'?format=textfile',timeout=45)
 emit('pan',r.status_code,len(r.content),r.text.split('*/')[-1][:900])
 open('flow547pan.tsv','wb').write(r.content)
year=2020
ds=nc.Dataset('https://tds.hycom.org/thredds/dodsC/GLBy0.08/expt_93.0/uv3z/'+str(year))
y,x,t,z=[ds[k][:].data for k in ['lat','lon','time','depth']]
emit('dims',len(y),len(x),len(t),float(z[0]),float(t[0]),float(x[0]),ds['time'].units,str(ds['water_u'])[:600])
for r in ['BB','SD','WA','OR','AK','BC']:
 try:
  cy,cx=coords[a.Region1==r].mean()
  ix=np.argmin(abs(x-(cx%360 if x.min()>=0 else cx)));iy=np.argmin(abs(y-cy))
  Y=slice(iy-10,iy+11);X=slice(ix-9,ix+10)
  U,V=[ds[k][::80,0,Y,X].astype(float).filled(np.nan) for k in ['water_u','water_v']]
  emit('ok',r,U.shape,int(np.isfinite(U).sum()),float(np.nanmedian(np.hypot(U,V))))
  np.savez_compressed('flow547'+r+'.npz',u=U,v=V,x=x[X],y=y[Y],time=t[::80])
 except Exception as e:emit('bad',r,str(e)[:160])
