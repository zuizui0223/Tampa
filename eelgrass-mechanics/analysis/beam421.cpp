// Inextensible planar beam. Ritz coordinates are normalized shifted Legendre
// curvature coefficients integrated once for angle, twice for position.
#include <cmath>
#include <algorithm>
#include <cstdio>
using namespace std;
constexpr int M=8, S=80;
constexpr double pi=3.141592653589793;

#include <vector>
#include <cmath>
#include <algorithm>
using namespace std;
extern "C" void instant(double *k,double *params,int n,int stride,double* out){
 for(int t=0;t<1;t+=stride)for(int j=0;j<101;j++){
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

// Returns the minimum vertical clearance of any material node.
// If asked, return its derivative with respect to the Ritz angles.
static double bed(double *q,double P[S][M],int n,int m,double ds,double *grad){
 double y=0,lo=1e8,J[M]={};
 for(int l=0;l<n;l++){
  double a=0;for(int i=0;i<m;i++)a+=q[i]*P[l][i];
  y+=ds*cos(a);
  if(grad){double t=-ds*sin(a);for(int i=0;i<m;i++)J[i]+=t*P[l][i];}
  if(y<lo){lo=y;if(grad)copy(J,J+m,grad);}
 }
 return lo;
}
extern "C" int solve421(double U,double T,double L,double b,double d,double EI,int m,int N,int cycles,int recordN,int constraint,double *params,int np,double *out,double *stats){
 double rho=1000,cd=2,cm=1,zeta=.02;
 int contact=0; double minY=L,peakAng=0,maxstep=0;
 double sig[404],start[M],speed[M];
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
  // Structural energy only. Fluid inertia is external work.
  auto energy=[&](double *q,double *v){
    double vx=0,vy=0,E=0;
    for(int i=0;i<m;i++)E+=.5*k*q[i]*q[i];
    for(int l=0;l<n;l++){
      double a=0,r=0;
      for(int i=0;i<m;i++){a+=P[l][i]*q[i];r+=P[l][i]*v[i];}
      double x=ds*cos(a)*r,y=-ds*sin(a)*r;
      E+=.5*ds*ms*(pow(vx+x/2,2)+pow(vy+y/2,2));vx+=x;vy+=y;
    }
    return E;
  };
  double sum=0,ref=0,angle=0,drift=0,peak[3]={},amax[3]={};
  double loads[6][101]={};
  bool ok=true;
  for(int it=0;it<N*cycles;it++){
   double time=h*(it+.5),u=U*sin(w*time),du=U*w*cos(w*time);
   bool record=it>=N*(cycles-recordN);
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
    rhs[j]-=f*rhs[i];A[j][i]=f;
   }
   for(int i=m-1;i>=0;i--){
    for(int j=i+1;j<m;j++)rhs[i]-=A[i][j]*acc[j];
    acc[i]=rhs[i]/A[i][i];
    force-=fa[i]*acc[i];
   }
   // Frictionless unilateral contact. Iteratively project midpoint and
   // end positions into the admissible half space in the effective mass metric.
   double cf[M]={},work=0,damp=0,cw=0,E0=0;
   if(constraint) {
    bool hit=false;
    for(int rep=0;rep<48;rep++){
     bool fixed=true;
     for(double frac:{0.5,1.0}){
      double z[M],J[M],vdir[M],dt=h*frac;
      for(int i=0;i<m;i++)z[i]=q[i]+dt*v[i]+.5*dt*dt*acc[i];
      if(bed(z,P,n,m,ds,nullptr)>=-1e-9*L)continue;
      double y=bed(z,P,n,m,ds,J);
      for(int i=0;i<m;i++){
       vdir[i]=J[i];for(int j=0;j<i;j++)vdir[i]-=A[i][j]*vdir[j];
      }
      double den=0;
      for(int i=m-1;i>=0;i--){
       for(int j=i+1;j<m;j++)vdir[i]-=A[i][j]*vdir[j];
       vdir[i]/=A[i][i];den+=J[i]*vdir[i];
      }
      if(den<=1e-18)return 3;
      for(int i=0;i<m;i++)acc[i]+=2*(-y+L*1e-10)*vdir[i]/(dt*dt*den);
      for(int i=0;i<m;i++)cf[i]+=2*(-y+L*1e-10)*J[i]/(dt*dt*den);
      fixed=false;hit=true;
     }
     if(fixed)break;
     if(rep==47)return 4;
    }
    if(hit)contact++;
   }
   if(record){
    E0=energy(q,v);
    for(int i=0;i<m;i++){
     double vm=v[i]+.5*h*acc[i];damp+=h*c*vm*vm;cw+=h*cf[i]*vm;
    }
    sum+=force*force;
    double rigid=L*(500*cd*b*u*abs(u)+(mf+ma)*du);
    ref+=rigid*rigid;
    double ex=0,ey=0;
    double X=0,Y=0,DX=0,DY=0,FX=0,FY=0,MB=0,MD=0,root=0,rot=0;
    // Curvature at the clamp uses normalized P_i(-1). Include elastic and
    // Kelvin-Voigt terms separately. No contact force in the integral check.
    for(int i=0;i<m;i++){
     double basis=(i%2?-1:1)*sqrt(2*i+1);
     root+=basis*(q[i]+h*v[i]/2+h*h*acc[i]/8);
     rot+=basis*(v[i]+h*acc[i]/2);
    }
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
     // Reconstruct fluid work at corrected midpoint independently of drag tangent.
     double mx=.5*(vx+x0),my=.5*(vy+y0),vn=mx*cos(a)-my*sin(a);
     double an=.5*((ax0+ex)*cos(a)-(ay0+ey)*sin(a)),rel=u*cos(a)-vn;
     double wd=h*ds*500*cd*b*rel*abs(rel)*vn;
     double wi=h*ds*(ma*(du*cos(a)-an)*vn+mf*du*mx);
     stats[5]+=wd;stats[6]+=wi;work+=wd+wi;
     stats[7]+=abs(wd)+abs(wi);
     double dragN=ds*500*cd*b*rel*abs(rel);
     double fx=dragN*cos(a),fy=-dragN*sin(a);
     double inert=ds*ma*(du*cos(a)-an);
     double wx=fx+inert*cos(a)+ds*mf*du,wy=fy-inert*sin(a);
     double xx=X+.5*ds*sin(a),yy=Y+.5*ds*cos(a);
     X+=ds*sin(a);Y+=ds*cos(a);
     DX+=fx;DY+=fy;FX+=wx;FY+=wy;
     MD+=yy*fx-xx*fy;
     MB+=yy*(wx-.5*ds*ms*(ax0+ex))-xx*(wy-.5*ds*ms*(ay0+ey));
     // Linear interpolation between material nodes. Forces in mN.
     while(point<=100 && point*n<=100*(l+1)){
      double f=point*n/100.-l;
      double rx=u-x0-f*(vx-x0),ry=-y0-f*(vy-y0);
      double x=point*.01,r=2*x-1,H[M+1]={1,r},ang=0,rate=0;
      for(int j=2;j<=m;j++)H[j]=((2*j-1)*r*H[j-1]-(j-1)*H[j-2])/j;
      for(int j=0;j<m;j++){
       double Q=j?(H[j+1]-H[j-1])/(2*sqrt(2*j+1)):x;
       ang+=Q*(q[j]+h*v[j]/2+h*h*acc[j]/8);
       rate+=Q*(v[j]+h*acc[j]/2);
      }
      sig[4*point]=rx;sig[4*point+1]=ry;sig[4*point+2]=ang;sig[4*point+3]=rate;
      peakAng=max(peakAng,abs(ang));maxstep=max(maxstep,h*abs(rate));
      point++;
     }
     int j=(l+1==n/4)?0:(l+1==n/2)?1:(l+1==n)?2:-1;
     if(j>=0){
      peak[j]=max(peak[j],((u-vx)*(u-vx)+vy*vy)/(U*U));
      amax[j]=max(amax[j],hypot(ex,ey));
     }
    }
    double vals[]={hypot(DX,DY),abs(k*root),abs(DX),abs(MB),abs(k*root+c*rot),abs(MD),hypot(FX,FY)};
    for(int f=0;f<7;f++){
     double& p=stats[13+7*(it/N-cycles+recordN)+f];
     p=max(p,vals[f]);
    }
    copy(sig,sig+404,out+404*(it-N*(cycles-recordN)));
   }
   for(int i=0;i<m;i++){
    double dq=h*(v[i]+h*acc[i]/2),dv=h*acc[i];
    q[i]+=dq;v[i]+=dv;
    if(!isfinite(q[i])||abs(q[i])>100)ok=false;

   }
   if(record){
    double de=energy(q,v)-E0;
    stats[8]+=damp;stats[9]+=cw;stats[10]+=de;
    stats[11]+=abs(de-work+damp-cw);stats[12]+=abs(cw);
   }
   if(record)minY=min(minY,bed(q,P,n,m,ds,nullptr));
   if(it==N*(cycles-1)-1)for(int i=0;i<m;i++){start[i]=q[i];speed[i]=v[i];}
   if(!ok)break;
   if(it==N*cycles-1)for(int i=0;i<m;i++)drift+=pow(q[i]-start[i],2)+pow((v[i]-speed[i])/w,2);
  }

 stats[0]=minY/L;stats[1]=peakAng;stats[2]=drift;stats[3]=double(contact)/(cycles*N);stats[4]=maxstep;
 return ok?0:2;
}

extern "C" void loads421(int N,double* k,double* params,int np,double* o){
 for(int i=0;i<3*N;i++)instant(k+404*i,params,np,1,o+202*np*(i/N));
}
