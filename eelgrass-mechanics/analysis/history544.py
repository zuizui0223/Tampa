exec(open('analysis/history535.py').read().split("emit('km'")[0].replace('R535','R544'))
import zarr
u='https://noaa-oar-hourly-gdp-pds.s3.amazonaws.com/experimental/gdp6h_ragged_dec24.zarr'
z=zarr.open_consolidated(u,mode='r')
emit('keys',list(z.array_keys()))
for k in ['time','latitude','longitude','lat','lon','ve','vn','ID']:
 if k in z:emit('meta',k,str(z[k].shape),str(z[k].chunks),str(z[k].attrs.asdict())[:200],str(z[k][:2]))
x,y=[z[k][:] for k in (['lon','lat'] if 'lat' in z else ['longitude','latitude'])]
x=np.where(x>180,x-360,x)
time=pd.to_datetime(z['time'][:],unit='s',origin='unix',errors='coerce')
w=(x<-115)&(x>-137)&(y>30)&(y<58)
emit('extent',w.sum(),str(time.min()),str(time.max()))
data=pd.DataFrame({'lon':x[w],'lat':y[w],'time':time[w],'u':z['ve'][:][w],'v':z['vn'][:][w]})
if 'rowsize' in z:data['id']=np.repeat(np.arange(len(z['rowsize'])),z['rowsize'][:])[w]
data.to_csv('drift544.csv',index=False)
