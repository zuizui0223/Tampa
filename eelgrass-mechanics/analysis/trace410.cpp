// Compile after beam405.cpp with instantaneous kinematics exported.
extern "C" void replay410(double U,int N,double *trace,double *params,int np,double* out,double* diag){
 for(int c=0;c<3;c++){
  double a[101]={},b[101]={};
  double* p=trace+c*N*404;
  for(int t=0;t<N;t++){
   double phase=2*pi*(t+.5)/N,x=sin(phase),y=cos(phase);
   for(int j=0;j<=100;j++){
    double v=U*x-p[t*404+4*j];
    a[j]+=2*v*x/N;b[j]+=2*v*y/N;
   }
  }
  for(int j=0;j<=100;j++){
   double amp=hypot(a[j],b[j]);
   diag[0]+=amp/U/303;
   diag[1]+=2*(amp-a[j])/U/303;
  }
  for(int t=0;t<N;t++){
   double phase=2*pi*(t+.5)/N,x=sin(phase),y=cos(phase);
   double z[404],aligned[404],*k=p+t*404;
   for(int j=0;j<=100;j++){
    int h=j*4;
    z[h]=U*x;z[h+1]=0;z[h+2]=k[h+2];z[h+3]=0;
    for(int r=0;r<4;r++) aligned[h+r]=k[h+r];
    aligned[h]+=(a[j]-hypot(a[j],b[j]))*x+b[j]*y;
   }
   for(int i=0;i<3;i++) instant(i==0?z:(i==1?aligned:k),params,np,1,out+202*np*(3*i+c));
  }
 }
}
