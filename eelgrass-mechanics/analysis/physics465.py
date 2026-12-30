from pathlib import Path
import sys,subprocess
# 0 reference, 1 KC, 2 KC+Re sensitivity, 3 skew only on 2, 4 shear only on 2, 5 both
mode=int(sys.argv[1])
for src,out in [('analysis/beam405.cpp','beam405'),('beam429.cpp','beam429')]:
 s=Path(src).read_text()
 def patch(a,b):
  global s
  assert s.count(a)==1,a
  s=s.replace(a,b)
 patch('int contact=0;',f'''constexpr int scenario={mode};
 double KC=U*T/b,Re=U*b/1e-6;
 if(scenario)cd=max(1.95,10*pow(max(1.7,KC),-1./3));
 if(scenario>=2)cd*=pow(clamp(Re/1000.,.1,10.),-.12);
 double skew=(scenario==3||scenario==5)?.20:0., shear=(scenario>=4)?.20:0.;
 int contact=0;''')
 patch('u=U*sin(w*time),du=U*w*cos(w*time);','''u=U*(sin(w*time)-skew*cos(2*w*time))/sqrt(1+skew*skew),du=U*w*(cos(w*time)+2*skew*sin(2*w*time))/sqrt(1+skew*skew);
   double bulk=u,dbulk=du,Z=0;''')
 patch('double C=cos(a),B=', '''double factor=1+shear*(2*(Z+.5*ds*cos(a))/L-1);
    Z+=ds*cos(a);u=bulk*factor;du=dbulk*factor;
    double C=cos(a),B=''')
 patch('int point=0;', 'Z=0;int point=0;')
 patch('double x0=vx', '''double factor=1+shear*(2*(Z+.5*ds*cos(a))/L-1);
     Z+=ds*cos(a);u=bulk*factor;du=dbulk*factor;
     double x0=vx''')
 patch('double rx=u-x0','double rx=bulk*(1+shear*(2*(Z-(1-f)*ds*cos(a))/L-1))-x0')
 Path(out+'new.cpp').write_text(s)
 subprocess.run(['g++','-std=c++17','-O3','-shared','-fPIC',out+'new.cpp','-o',out+'.so'],check=True)
