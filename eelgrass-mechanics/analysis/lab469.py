import sys
mode=int(sys.argv[1])
import numpy as np,ctypes as ct,json
# Jacobsen et al JFM 880 (2019) doi 10.1017/jfm.2019.739
# Tables 2,3 and approximate graphical readings of Figs 6,7a,12b.
# case, width, thickness, E, speed, period, water excursion, tip range/aw, phase deg, Cd band
cases=[('a',.01,.0005,3.3e9,.077,2,.025,4.1,-9,6,9),
 ('b',.01,.0005,3.3e9,.194,3,.087,2.1,7,1,2.5),
 ('c',.008,.0016,2.2e9,.077,2,.025,1.4,79,3,5),
 ('d',.008,.0016,2.2e9,.194,3,.087,1.65,29,2,3)]
fn=ct.CDLL('./beam429.so').solve429
ptr=np.ctypeslib.ndpointer(dtype=float,flags='C_CONTIGUOUS')
fn.argtypes=[ct.c_double]*6+[ct.c_int]*5+[ptr,ct.c_int,ptr,ptr,ct.c_double]
for case,b,d,E,U,T,aw,span,phase,lo,hi in cases:
 for nm,N,cycles in [(8,1200,24),(10,2400,36)]:
  k=np.empty((3,N,101,4));s=np.zeros(34)
  assert fn(U,T,.30,b,d,E*b*d**3/12,nm,N,cycles,3,1,np.zeros(5),0,k,s,1.)==0
  tip=.3*np.trapezoid(np.sin(k[:,:,:,2]),dx=.01,axis=2)
  extent=np.ptp(tip,axis=1).mean()
  theta=(np.arange(N)+.5)*2*np.pi/N;phi=360*(np.argmax(-np.cos(theta)-(.1 if mode in [3,5] else 0)*np.sin(2*theta))+.5)/N;lag=(phi-(tip.argmax(1)+.5)*360/N+180)%360-180
  print('R469',json.dumps([mode,case,nm,span*aw,extent,phase,lag.mean(),lo,hi,s[13:].reshape(3,7)[:,2].mean(),s[2],s[3],s[11]/(s[7]+s[12])]))
