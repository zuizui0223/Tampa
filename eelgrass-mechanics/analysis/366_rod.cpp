// Uniform horizontal sinusoid, immersed rigid blade on a basal torsion spring.
// SI units. Four-point Gaussian quadrature on [0,1]. RK4 with adaptive step count per period.
#include <cmath>
#include <algorithm>
using namespace std;
extern "C" void solve(int n, double* input,double* output,int steps){
 constexpr double pi=3.141592653589793;
 const double x[]={.0694318442,.3300094782,.6699905218,.9305681558};
 const double a[]={.1739274226,.3260725774,.3260725774,.1739274226};
 for(int i=0;i<n;i++){
  double* p=input+i*10;
  double U=p[0],T=p[1],L=p[2],b=p[3],d=p[4],EI=p[5],rho=p[6],cd=p[7],cm=p[8],K=p[9]*EI/L;
  double w=2*pi/T,ma=cm*1000*pi*b*b/4,mf=1000*b*d,I=(rho*b*d+ma)*L*L*L/3,B=(1000-rho)*9.81*b*d*L*L/2;
  int N=max({steps,int(12*T*sqrt((K+abs(B))/I)),int(1.5*T*1000*b*cd*U/(rho*b*d+ma))});
  double h=T/N,q=0,v=0;
  double maxr[2]={},mid=0,sum=0,ref=0,angle=0,drift=0;
  auto rhs=[&](double t,double Q,double V,bool record){
   double u=U*sin(w*t),du=U*w*cos(w*t),c=cos(Q),s=sin(Q);
   double D=0,M=0;
   for(int j=0;j<4;j++){
    double r=u*c-L*x[j]*V,drag=.5*1000*cd*b*r*abs(r)*a[j];
    D+=drag; M+=drag*x[j];
   }
   double acc=((M+(ma+mf)*du*c/2)*L*L-K*Q-B*s)/I;
   if(record){
    double F=(D+ma*(du*c-L*acc/2))*c+mf*du;
    double R=.5*1000*cd*b*u*abs(u)+(ma+mf)*du;
    sum+=F*F;ref+=R*R;angle=max(angle,abs(Q));
    for(int j=0;j<2;j++){
     double z=L*V*(j==0?1:.5);
     maxr[j]=max(maxr[j],((u*c-z)*(u*c-z)+u*u*s*s)/(U*U));
    }
   }
   return acc;
  };
  for(int cycle=0;cycle<12;cycle++){
   double q0=q,v0=v;
   for(int j=0;j<N;j++){
    double t=j*h,A=rhs(t,q,v,cycle==11),vb=v+h*A/2;
    double B1=rhs(t+h/2,q+h*v/2,vb,false),vc=v+h*B1/2;
    double C=rhs(t+h/2,q+h*vb/2,vc,false),vd=v+h*C;
    double D=rhs(t+h,q+h*vc,vd,false);
    q+=h*(v+2*vb+2*vc+vd)/6;v+=h*(A+2*B1+2*C+D)/6;
   }
   drift=hypot(q-q0,(v-v0)/w);
  }
  double* o=output+5*i;
  o[0]=maxr[0];o[1]=maxr[1];o[2]=sqrt(sum/ref);o[3]=angle;o[4]=drift;
 }
}
