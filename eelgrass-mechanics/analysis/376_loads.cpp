#include <cmath>
#include <algorithm>
using namespace std;
extern "C" void body(double *k,double *params,int n,int stride,double* out){
 for(int t=0;t<600;t+=stride)for(int j=0;j<101;j++){
  double *p=k+4*(101*t+j);
  // local angle measured clockwise from vertical. Evaluated at the support.
  double c=cos(p[2]),s=sin(p[2]);
  for(int i=0;i<n;i++){
   double *r=params+5*i,L=r[0],pivot=r[1],C=c*r[2]-s*r[3],S=s*r[2]+c*r[3];
   double un=p[0]*C-p[1]*S,ut=p[0]*S+p[1]*C;
   // Body coordinate in mm. Integrate |un - omega*x| (un - omega*x)
   // and its moment exactly, splitting at any reversal.
   double F=0,M=0,left=-L*pivot,right=left+L,w=.001*p[3];
   auto piece=[&](double lo,double hi){
    double mid=.5*(lo+hi),d=.5*(hi-lo),v=un-w*mid;
    double fac=(v<0?-1.:1.)*.05*L*(hi-lo);
    double force=fac*(v*v+w*w*d*d/3);
    F+=force; M+=mid*force-fac*2*v*w*d*d/3;
   };
   if(w!=0 && un/w>left && un/w<right){piece(left,un/w);piece(un/w,right);}
   else piece(left,right);
   double A=.5*.1*L*L*r[4]*ut*abs(ut);
   double *o=out+2*(101*i+j);
   o[0]=max(o[0],sqrt(F*F+A*A));
   o[1]=max(o[1],abs(M));
  }
 }
}
