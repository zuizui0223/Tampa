#include <cmath>
#include <vector>
#include <algorithm>
#include <cassert>
using namespace std;
// First encounters with a moving, finite-width blade. Horizontal, vertical,
// spanwise particle velocities: U sin(wt), -ws, vc. Unit volume concentration.
extern "C" int sweep(const double*k,double U,double T,double b,double ws,double vc,double delta,int phase,int ny,int nx,int stride,double*out){
 const double pi=acos(-1),L=.15,dy=(L+ws*T)/ny,dx=.50/nx;
 // At given initial y and x, swept z interval is translated monotonically.
 // Only the part not covered at the previous crossing is new.
 vector<short>last(ny*nx,-1);
 vector<double> prev(ny),pos(ny,-1);
 for(int step=0;step<=600;step+=stride){
  int t=(step+phase)%600;
  double dt=step*T/600.,X[101],Y[101];
  X[0]=U*T/(2*pi)*cos(2*pi*(t+.5)/600.);
  Y[0]=ws*dt;
  for(int j=0;j<100;j++){
   double th=.5*(k[4*(101*t+j)+2]+k[4*(101*t+j+1)+2]);
   X[j+1]=X[j]+L*.01*sin(th);Y[j+1]=Y[j]+L*.01*cos(th);
   if(Y[j+1]<=Y[j])return 1;
  }
  int j=0;
  for(int h=0;h<ny;h++){
   double y=(h+.5)*dy;
   if(y<Y[0]||y>Y[100]){pos[h]=-1;continue;}
   while(j<99&&Y[j+1]<y)j++;
   double f=(y-Y[j])/(Y[j+1]-Y[j]),x=X[j]+f*(X[j+1]-X[j]);
   if(delta>0)x-=X[0]*exp(-y/delta);
   if(pos[h]>=0&&x!=prev[h]){
    int a=ceil((min(x,prev[h])+.25)/dx-.5),e=ceil((max(x,prev[h])+.25)/dx-.5);
    if(a<0||e>nx)return 2;
    for(int l=a;l<e;l++){
     double r=(((l+.5)*dx-.25)-prev[h])/(x-prev[h]);
     int bin=clamp(int((pos[h]+r*(j+f-pos[h]))*.1),0,9);
     auto &z=last[h*nx+l];
     double fresh=z<0?1.:min(1.,vc*(step-z)*T/600./b);
     out[bin]+=fresh*dx*dy*b;out[10+bin]+=dx*dy*b;
     z=step;
    }
   }
   prev[h]=x;pos[h]=j+f;
  }
 }
 return 0;
}
