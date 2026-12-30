// Inextensible planar beam. Ritz coordinates are normalized shifted Legendre
// curvature coefficients integrated once for angle, twice for position.
#include <cmath>
#include <algorithm>
#include <cstdio>
using namespace std;
constexpr int M=8, S=80;
constexpr double pi=3.141592653589793;
int main(){
 double U,T,L,b,d,EI,rho,cd,cm,zeta;
 int m,N,cycles;
 while(scanf("%lf%lf%lf%lf%lf%lf%lf%lf%lf%lf%d%d%d",&U,&T,&L,&b,&d,&EI,&rho,&cd,&cm,&zeta,&m,&N,&cycles)==13){
  if(m<1||m>M||N<10||cycles<2)return 1;
  const int n=8*m;
  const double ds=L/n,h=T/N,w=2*pi/T,ms=rho*b*d,mf=1000*b*d,ma=cm*1000*pi*b*b/4;
  const double w1=pow(1.875104,2)*sqrt(EI/(ms+ma))/L/L,k=EI/L,c=2*zeta*k/w1;
  double P[S][M]={},q[M]={},v[M]={},acc[M]={};
  for(int l=0;l<n;l++){
   double x=(l+.5)/n,r=2*x-1,p[M+1]={1,r};
   for(int i=2;i<=m;i++)p[i]=((2*i-1)*r*p[i-1]-(i-1)*p[i-2])/i;
   P[l][0]=x;
   for(int i=1;i<m;i++)P[l][i]=(p[i+1]-p[i-1])/(2*sqrt(2*i+1));
  }
  double sum=0,ref=0,angle=0,drift=0,peak[3]={},amax[3]={};
  double loads[6][101]={};
  bool ok=true;
  for(int it=0;it<N*cycles;it++){
   double time=h*(it+.5),u=U*sin(w*time),du=U*w*cos(w*time);
   bool record=it>=N*(cycles-1);
   double A[M][M]={},rhs[M]={},jx[M]={},jy[M]={},ax=0,ay=0;
   double force=0,fa[M]={},vx=0,vy=0;
   for(int i=0;i<m;i++){
    A[i][i]=k*h*h/4+c*h/2;
    rhs[i]=-k*(q[i]+h*v[i]/2)-c*v[i];
   }
   for(int l=0;l<n;l++){
    double a=0,omega=0;
    for(int i=0;i<m;i++){
     a+=P[l][i]*(q[i]+h*v[i]/2+h*h*acc[i]/8);
     omega+=P[l][i]*(v[i]+h*acc[i]/2);
    }
    if(record)angle=max(angle,abs(a));
    double C=cos(a),B=sin(a),dx[M],dy[M],jn[M],r=u*C;
    double bx=ax-.5*ds*omega*omega*B,by=ay-.5*ds*omega*omega*C;
    ax-=ds*omega*omega*B;ay-=ds*omega*omega*C;
    for(int i=0;i<m;i++){
     double f=ds*P[l][i];
     dx[i]=jx[i]+.5*f*C;dy[i]=jy[i]-.5*f*B;
     jx[i]+=f*C;jy[i]-=f*B;
     jn[i]=dx[i]*C-dy[i]*B;
     r-=jn[i]*v[i];
    }
    double drag=500*cd*b*r*abs(r),tangent=500*cd*b*abs(r)*h;
    double normal=drag+ma*(du*C-bx*C+by*B);
    force+=ds*(mf*du+normal*C);
    for(int i=0;i<m;i++){
     fa[i]+=ds*(ma+tangent)*jn[i]*C;
     rhs[i]+=ds*(jn[i]*normal+dx[i]*(mf*du-ms*bx)+dy[i]*((mf-ms)*9.81-ms*by));
     for(int j=0;j<m;j++)A[i][j]+=ds*(ms*(dx[i]*dx[j]+dy[i]*dy[j])+(ma+tangent)*jn[i]*jn[j]);
    }
   }
   for(int i=0;i<m;i++)for(int j=i+1;j<m;j++){
    double f=A[j][i]/A[i][i];
    for(int l=i;l<m;l++)A[j][l]-=f*A[i][l];
    rhs[j]-=f*rhs[i];
   }
   for(int i=m-1;i>=0;i--){
    for(int j=i+1;j<m;j++)rhs[i]-=A[i][j]*acc[j];
    acc[i]=rhs[i]/A[i][i];
    force-=fa[i]*acc[i];
   }
   if(record){
    sum+=force*force;
    double rigid=L*(500*cd*b*u*abs(u)+(mf+ma)*du);
    ref+=rigid*rigid;
    double ex=0,ey=0;
    int point=0;
    for(int l=0;l<n;l++){
     double a=0,s=0,g=0;
     for(int i=0;i<m;i++){
      a+=P[l][i]*(q[i]+h*v[i]/2+h*h*acc[i]/8);
      s+=P[l][i]*(v[i]+h*acc[i]/2);
      g+=P[l][i]*acc[i];
     }
     double x0=vx,y0=vy,ax0=ex,ay0=ey;
     vx+=ds*cos(a)*s;vy-=ds*sin(a)*s;
     ex+=ds*(g*cos(a)-s*s*sin(a));ey-=ds*(g*sin(a)+s*s*cos(a));
     // Linear interpolation between material nodes. Forces in mN.
     while(point<=100 && point*n<=100*(l+1)){
      double f=point*n/100.-l;
      double rx=u-x0-f*(vx-x0),ry=-y0-f*(vy-y0);
      double gx=du-ax0-f*(ex-ax0),gy=-ay0-f*(ey-ay0);
      double drag=5*sqrt(rx*rx+ry*ry);
      for(int j=0;j<4;j++){
       // Effective mass, mg: neutrally buoyant particle + added mass.
       double mass=(j==0?0:j==1?3:j==2?15:45)*.001;
       double fx=drag*rx+mass*gx,fy=drag*ry+mass*gy;
       double mag2=fx*fx+fy*fy;
       loads[j][point]=max(loads[j][point],mag2);
       if(j==2){
        loads[4][point]+=mag2/N;
        loads[5][point]+=mag2*mag2/N;
       }
      }
      point++;
     }
     int j=(l+1==n/4)?0:(l+1==n/2)?1:(l+1==n)?2:-1;
     if(j>=0){
      peak[j]=max(peak[j],((u-vx)*(u-vx)+vy*vy)/(U*U));
      amax[j]=max(amax[j],hypot(ex,ey));
     }
    }
   }
   for(int i=0;i<m;i++){
    double dq=h*(v[i]+h*acc[i]/2),dv=h*acc[i];
    q[i]+=dq;v[i]+=dv;
    if(!isfinite(q[i])||abs(q[i])>100)ok=false;

   }
   static double start[M],speed[M];
   if(it==N*(cycles-1)-1)for(int i=0;i<m;i++){start[i]=q[i];speed[i]=v[i];}
   if(!ok)break;
   if(it==N*cycles-1)for(int i=0;i<m;i++)drift+=pow(q[i]-start[i],2)+pow((v[i]-speed[i])/w,2);
  }
  printf("%.10g %.10g %.10g",ok?sqrt(sum/ref):-1,angle,sqrt(drift));
  for(double x:peak)printf(" %.10g",x);
  for(double x:amax)printf(" %.10g",x);
  for(int j=0;j<6;j++)for(double x:loads[j])printf(" %.10g",j==5?sqrt(sqrt(x)):sqrt(x));
  puts("");
 }
}
