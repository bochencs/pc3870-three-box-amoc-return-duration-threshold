// Post-overshoot AMOC. Compile in IEEE binary64, nearest mode, FMA disabled.
// c++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off verify.cpp -o verify
#include <algorithm>
#include <array>
#include <cassert>
#include <cfenv>
#include <cfloat>
#include <type_traits>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <iomanip>
#include <limits>
#include <vector>
using std::max; using std::min; using std::cout; using std::endl;
void demand(bool ok, const char* s){if(!ok){std::cerr<<"FAIL "<<s<<endl; std::exit(1);}}
double up(double a){return std::nextafter(a,INFINITY);}
double dn(double a){return std::nextafter(a,-INFINITY);}
struct I{
 double l,r;
 I(double a=0):l(a),r(a){}
 I(double a,double b):l(a),r(b){demand(a<=b,"invalid interval");}
 double mid()const{return 0.5*(l+r);}
 double mag()const{return max(std::abs(l),std::abs(r));}
};
I operator+(I a,I b){return {dn(a.l+b.l),up(a.r+b.r)};}
I operator-(I a){return {-a.r,-a.l};}
I operator-(I a,I b){return a+(-b);}
I operator*(I a,I b){
 double s=a.l*b.l,t=a.l*b.r,u=a.r*b.l,v=a.r*b.r;
 return {dn(min(min(s,t),min(u,v))),up(max(max(s,t),max(u,v)))};
}
I operator/(I a,I b){demand(b.r<0||b.l>0,"denominator");return a*I(dn(1/b.r),up(1/b.l));}
I sym(double x){return {-x,x};}
I sq(I a){return {a.l<=0&&a.r>=0?0:dn(min(a.l*a.l,a.r*a.r)),up(a.mag()*a.mag())};}
double root(I i){return up(std::sqrt(i.r));}
double norm(I x,I y){return root(sq(x)+sq(y));}
I dec(double x){return {dn(x),up(x)};}
std::ostream& operator<<(std::ostream& os,I x){return os<<"["<<x.l<<","<<x.r<<"]";}
const I vn=I(3683)/10000,vt=I(5418)/10000,vi=I(1486)/1000;
const I k=I(1762)/1000,ks=I(1872)/1000,S=I(-573)/1000,B=I(-462)/1000;
const I al=I(12)/100,mu=I(22)/100,ga=I(36)/100,lam=I(162)/10;
const I C=I(-2932919)/10000000;
const I ca=I(315)/1000/vn,cb=I(315)/1000/vt,fac=lam/(1+lam*al*mu);
const I qx=fac*79/100,q0=fac*(al*4049/1000-S*79/100),qs=-fac*al*1926/1000;
const I N0=I(35)*(I(486)/1000+I(1311)/10000*34/100),Ns=-I(35)*1311/10000*24/100;
const I T0=I(35)*(I(-997)/1000+I(6961)/10000*34/100),Ts=-I(35)*6961/10000*24/100;
const I z0=ga*S+(1-ga)*C/vi,zx=-(1-ga)*vn/vi,zy=-1-(1-ga)*vt/vi;
const I xi=-35*ca;
I Q(I x,I s){return q0+qx*x+qs*s;}
I Z(I x,I y){return z0+zx*x+zy*y;}
I N(I x,I s){return x+(N0+Ns*s)/(k+Q(x,s));}
struct Field{
 I f,g,fx,fy,gx,gy,fs,gs;
 Field(I x,I y,I s){
  I q=Q(x,s),z=Z(x,y);
  f=ca*((k+q)*(y-x)-N0-Ns*s);
  g=cb*(k*(x-y)+ks*(S-y)+q*z-T0-Ts*s);
  fx=ca*(qx*(y-x)-k-q); fy=ca*(k+q);
  gx=cb*(k+qx*z+q*zx); gy=cb*(-k-ks+q*zy);
  fs=ca*(qs*(y-x)-Ns); gs=cb*(qs*z-Ts);
 }
};
struct Point{I x,y;};
std::ostream& operator<<(std::ostream& os,Point z){return os<<z.x<<" "<<z.y;}
I det(const Field&a){return a.fx*a.gy-a.fy*a.gx;}
Point diff(const Field&a){
 I d=det(a);return {(a.fy*a.gs-a.gy*a.fs)/d,(a.gx*a.fs-a.fx*a.gs)/d};
}
I pnull(I x,I s){return Field(x,N(x,s),s).g;}
// A bracket for each s interval. Uniqueness on the positive-flow strong branch
// follows independently from the cubic sign argument.
Point strong(I s){
 double a=-.31,b=.35;
 for(int i=0;i<54;i++){double c=(a+b)/2;if(pnull(c,s.mid()).mid()>0)a=c;else b=c;}
 double h=2e-13+4*(s.r-s.l),c=(a+b)/2;
 for(int j=0;j<8;j++,h*=1.5){
  I x(c-h,c+h);
  if(pnull(x.l,s).l>0&&pnull(x.r,s).r<0&&Q(x,s).l>1){
   for(int i=0;i<2;i++){
    Field a(x,N(x,s),s);I sl=diff(a).x;
    demand(det(a).l>0&&sl.l>0,"strong derivative");
    // Pin the branch at the center before using the implicit derivative.
    I w(c-2e-13,c+2e-13);
    demand(pnull(w.l,s.mid()).l>0&&pnull(w.r,s.mid()).r<0,"strong midpoint");
    x=w+sl*(s-s.mid());
   }
   return {x,N(x,s)};
  }
 }
 demand(false,"strong bracket");return {};
}
const I U=I(844)/1000,hm=I(826)/1000,hn=I(36)/100,rad=I(133)/1000;
double distance(Point z,Point b,I s){return norm(U*(z.x-b.x),z.y-b.y+(hm-hn*s)*(z.x-b.x));}
double fresh=0,initial=0,center=0;
// Additional checks for strong equilibria even under frozen freshwater anomalies.
void perturbed(Point b,I s){
 I forcing=35*sym(fresh)*4*s*(1-s);
 I x=b.x+sym((I(35)/1000).r);
 auto n=[&](I u){return N(u,s)+forcing/(k+Q(u,s));};
 demand(Field(x.l,n(x.l),s).g.l>0&&Field(x.r,n(x.r),s).g.r<0,"perturbed bracket");
 Field a(x,n(x),s);
 demand(Q(x,s).l>8 && (a.fx+a.gy).r<0 &&det(a).l>0,"perturbed equilibrium");
}
void ellipse(){
 constexpr int ns=2048,nt=512;
 double fmax=-1e9,dmax=-1e9,qmin=1e9;
 for(int i=0;i<ns;i++){
  I s(double(i)/ns,double(i+1)/ns),h=hm-hn*s;
  Point b=strong(s);perturbed(b,s); Field a(b.x,b.y,s);Point v=diff(a);
  for(int j=0;j<nt;j++){
   // [-27/64,27/64] includes [-tan(pi/8),tan(pi/8)]
   I t((j-nt/2)*54./(64*nt),(j-nt/2+1)*54./(64*nt));
   I co=(1-sq(t))/(1+sq(t)),si=2*t/(1+sq(t));
   for(int m=0;m<4;m++){
    I X=co/U,Y=si-h*X;
    I l=U*co+h*si;
    I lin=l*(a.fx*X+a.fy*Y)+si*(a.gx*X+a.gy*Y);
    I cub=rad*qx*X*(l*ca*(Y-X)+si*cb*(zx*X+zy*Y));
    I mov=-(l*v.x+si*(v.y+hn*rad*X))/(5*rad);
    I nf=sym(fresh)*xi*4*s*(1-s)*l/rad;
    fmax=max(fmax,max(lin.r,(lin+cub+nf).r)); dmax=max(dmax,(lin+cub+mov+nf).r);
    qmin=min(qmin,Q(b.x+rad*X,s).l);
    I t1=co;co=-si;si=t1;
   }
  }
 }
 cout<<"ellipse normalized derivative ceilings frozen "<<fmax<<" moving "<<dmax<<" q floor "<<qmin<<endl;
 demand(fmax<dec(-.833).l&&dmax<dec(-.0968).l&&qmin>dec(7.42).r,"ellipse");
}
constexpr int deg=9;
template<class T> using Poly=std::array<T,deg+1>;
template<class T> T coeff(const Poly<T>&x,int i){return i<0||i>deg?T(0):x[i];}
template<class T> T conv(const Poly<T>&x,const Poly<T>&y,int j){
 T sum=0;
 for(int i=max(0,j-deg);i<=min(j,deg);i++)sum=sum+x[i]*y[j-i];
 return sum;
}
I val(const Poly<double>&a,I t){
 I z=a[deg];for(int i=deg-1;i>=0;i--)z=z*t+a[i];return z;
}
struct FG{
 // polynomial coefficients of the positive-flow field
 I f0,fx,fy,fs,fxx,fxy,fxs,fys;
 I g0,gx,gy,gs,gxx,gxy,gxs,gys;
 FG(){
  Field a(0,0,0);
  f0=a.f;fx=a.fx;fy=a.fy;fs=a.fs;fxx=-ca*qx;fxy=ca*qx;fxs=-ca*qs;fys=ca*qs;
  g0=a.g;gx=a.gx;gy=a.gy;gs=a.gs;gxx=cb*qx*zx;gxy=cb*qx*zy;gxs=cb*qs*zx;gys=cb*qs*zy;
 }
 template<class T> static T c(I w){if constexpr(std::is_same_v<T,double>)return w.mid();else return w;}
 template<class T> void eval(const Poly<T>&x,const Poly<T>&y,T s,T ds,int j,T& f,T& g)const{
  T xx=conv(x,x,j),xy=conv(x,y,j);
  f=c<T>(fxx)*xx+c<T>(fxy)*xy; g=c<T>(gxx)*xx+c<T>(gxy)*xy;
  if(j<=deg+1){
   T u=coeff(x,j),v=coeff(y,j),us=s*u+ds*coeff(x,j-1),vs=s*v+ds*coeff(y,j-1);
   f=f+c<T>(fx)*u+c<T>(fy)*v+c<T>(fxs)*us+c<T>(fys)*vs;
   g=g+c<T>(gx)*u+c<T>(gy)*v+c<T>(gxs)*us+c<T>(gys)*vs;
   if(j==0){f=f+c<T>(f0)+c<T>(fs)*s;g=g+c<T>(g0)+c<T>(gs)*s;}
   if(j==1){f=f+c<T>(fs)*ds;g=g+c<T>(gs)*ds;}
  }
 }
} fg;
// Differential inequality for an error norm in normalized step time.
// If a negative coefficient is available it contracts the initial error.
double nextR(double r,I lambda,I beta){
 demand(lambda.r<1,"step too large");
 I den=I(1)-lambda.r;
 return (lambda.r<0?I(r)/den+beta:(r+beta)/den).r;
}
constexpr int nsep=2048;
std::vector<I> atlas;
I sepstep(I a,double y,I h){
 if(h.r==0)return a;
 Poly<double> x{},v{},g{};x[0]=a.mid();v[0]=y;v[1]=-h.mid();
 for(int j=0;j<deg;j++){
  double f;fg.eval(x,v,1.,0.,j,f,g[j]);
  double s=-h.mid()*f;
  for(int i=1;i<=j;i++)s-=i*x[i]*g[j+1-i];
  x[j+1]=s/((j+1)*g[0]);
 }
 // Evaluate every coefficient of x' g + h f using interval arithmetic.
 Poly<I> X{},Y{};
 for(int i=0;i<=deg;i++){X[i]=x[i];Y[i]=v[i];}
 Y[1]=-h;
 std::array<I,2*deg+1> gs{},fs{};
 for(int j=0;j<=2*deg;j++)fg.eval(X,Y,I(1),I(0),j,fs[j],gs[j]);
 I err=0;
 for(int j=0;j<3*deg;j++){
  I c=j<=2*deg?h*fs[j]:I(0);
  for(int i=max(1,j+1-2*deg);i<=min(deg,j+1);i++)c=c+i*X[i]*gs[j+1-i];
  err=err+c.mag();
 }
 I tr=val(x,{0,1}),w=I(y)-I(0,1)*h,finish=val(x,1);
 double r=(a-x[0]).mag(),tube=r*1.05+1e-10;
 for(int j=0;j<8;j++,tube*=1.1){
  I b=tr+sym(tube);
  Field z(b,w,1),zc(b.mid(),w,1);
  demand(z.g.l>0&&Q(b,1).l>0&&b.r<.26,"separatrix strip");
  I num=zc.fx*zc.g-zc.gx*zc.f+(b-b.mid())*2*(fg.fxx*z.g-fg.gxx*z.f);
  I lambda=-h*num/sq(z.g);
  double n=nextR(r,lambda,err/z.g);
  if(n<tube&&r<tube)return finish+sym(n);
 }
 demand(false,"separatrix tube");return {};
}
I sepnode(double y){
 demand(y>=1.5&&y<=7,"atlas domain");
 int j=int((7-y)*nsep);double v=7.-j/double(nsep);
 if(y==v)return atlas.at(j);
 return sepstep(atlas.at(j),v,I(v)-y);
}
I sep(I y){return {sepnode(y.r).l,sepnode(y.l).r};}
void sepbuild(){
 I saddle(dec(-.850320).l,dec(-.850319).r);
 demand(pnull(saddle.l,1).r<0&&pnull(saddle.r,1).l>0,"saddle signs");
 I sy=N(saddle,1);
 demand(sy.l>7&&sy.r<7.22&&N(dec(-.8435),1).r<7,"stable start");
 cout<<"saddle "<<saddle<<" "<<sy<<endl;
 atlas.push_back(I(saddle.l,dec(-.8435).r));
 for(int i=0;i<11*nsep/2;i++)atlas.push_back(sepstep(atlas.back(),7.-i/double(nsep),1./nsep));
 for(double y:{7.,6.875,6.75,6.5,5.,3.,2.375,2.,1.5})cout<<"separator "<<y<<" "<<sep(y)<<endl;
}
// Contain true trajectories in a weighted Euclidean ball around a polynomial.
// Time per step is rescaled to [0,1]. The polynomial is only a proposal.
const I U0=I(7)/8,M0=I(1)/2;
const double yfac=root(1+sq(M0/U0));
double en(I x,I y){return norm(U0*x,y+M0*x);}
struct Ball{
 double x,y,r;
 Ball()=default;
 Ball(I a,I b):x(a.mid()),y(b.mid()),r(en(a-x,b-y)){}
 Point box()const{return {x+sym((I(r)/U0).r),y+sym((I(r)*yfac).r)};}
};
using Dvec=std::array<Ball,5>;  // state, and derivatives wrt time, x(0), y(0), freshwater
using DB=std::array<Poly<double>,5>;
using DI=std::array<Poly<I>,5>;
template<class T> T noise(int j,T u,T step){
 switch(j){case 0:return 4*FG::c<T>(xi)*u*(1-u);case 1:return 4*FG::c<T>(xi)*(1-2*u)*step;
 case 2:return -4*FG::c<T>(xi)*step*step;default:return 0;}
}
template<class T> void jacprod(const Poly<T>&x,const Poly<T>&y,const Poly<T>&u,const Poly<T>&v,
                                T s,T ds,int j,T& f,T& g){
 T a=coeff(u,j),b=coeff(v,j),sa=s*a+ds*coeff(u,j-1),sb=s*b+ds*coeff(v,j-1);
 T xx=2*conv(x,u,j),xy=conv(x,v,j)+conv(y,u,j);
 f=fg.c<T>(fg.fx)*a+fg.c<T>(fg.fy)*b+fg.c<T>(fg.fxx)*xx+fg.c<T>(fg.fxy)*xy
   +fg.c<T>(fg.fxs)*sa+fg.c<T>(fg.fys)*sb;
 g=fg.c<T>(fg.gx)*a+fg.c<T>(fg.gy)*b+fg.c<T>(fg.gxx)*xx+fg.c<T>(fg.gxy)*xy
   +fg.c<T>(fg.gxs)*sa+fg.c<T>(fg.gys)*sb;
}
template<int count> bool step(Dvec& z,I d,double t,double h,double s,double ds,double& xmin){
 DB x{},y{};DI X{},Y{};
 for(int i=0;i<count;i++){x[i][0]=z[i].x;y[i][0]=z[i].y;}
 double dc=d.mid();
 for(int j=0;j<deg;j++){
  double f,g;fg.eval(x[0],y[0],s,ds,j,f,g);f+=center*noise(j,t,h);
  x[0][j+1]=h*dc*f/(j+1);y[0][j+1]=h*dc*g/(j+1);
  for(int i=1;i<count;i++){
   double a,b;jacprod(x[0],y[0],x[i],y[i],s,ds,j,a,b);
   if(i==4)a+=noise(j,t,h);
   x[i][j+1]=h*(dc*a+(i==1?f:0))/(j+1);
   y[i][j+1]=h*(dc*b+(i==1?g:0))/(j+1);
  }
 }
 for(int i=0;i<count;i++)for(int j=0;j<=deg;j++){X[i][j]=x[i][j];Y[i][j]=y[i][j];}
 std::array<I,count> errs{};
 for(int j=0;j<=2*deg;j++){
  I f,g;fg.eval(X[0],Y[0],I(s),I(ds),j,f,g);f=f+center*noise(j,I(t),I(h));
  for(int i=0;i<count;i++){
   I u=f,v=g;
   if(i>0)jacprod(X[0],Y[0],X[i],Y[i],I(s),I(ds),j,u,v);
   if(i==4)u=u+noise(j,I(t),I(h));
   I a=(j+1)*coeff(X[i],j+1)-h*(dc*u+(i==1?f:I(0)));
   I b=(j+1)*coeff(Y[i],j+1)-h*(dc*v+(i==1?g:I(0)));
   errs[i]=errs[i]+en(a,b);
  }
 }
 I u=val(x[0],{0,1}),v=val(y[0],{0,1}),w=s+I(0,1)*ds,dd=d-dc;
 double old=z[0].r;
 Field f(u,v,w);
 I bias=sym(fresh)*xi*4*I(t,t+h)*(1-I(t,t+h));
 I forced=I(h)*(I(dd.mag())*en(f.f+center*xi*4*I(t,t+h)*(1-I(t,t+h)),f.g)+I(d.mag())*en(bias,0))+errs[0];
 double tube=(old+forced.r)*1.25+1e-11;
 double n=0;I lambda;
 for(int j=0;;j++,tube*=1.5){
  if(j==8||tube>.14)return false;
  I x0=u+sym((I(tube)/U0).r),y0=v+sym((I(tube)*yfac).r);
  if(Q(x0,w).l<=0)return false;
  Field a(x0,y0,w);
  I A=a.fx-M0*a.fy,B0=U0*a.fy,C0=(a.gx+M0*(A-a.gy))/U0,D=a.gy+M0*a.fy;
  lambda=I(h)*d*(A+D+root(sq(A-D)+sq(B0+C0)))/2;
  if(lambda.r>=.7)return false;
  n=nextR(old,lambda,forced);
  if(old<tube&&n<tube){xmin=min(xmin,x0.l);break;}
 }
 for(int i=0;i<count;i++){
  if(i>0){
   I a=val(x[i],{0,1}),b=val(y[i],{0,1});
   I ex=sym((I(tube)/U0).r),ey=sym((I(tube)*yfac).r);
   I df=(2*fg.fxx*ex+fg.fxy*ey)*a+fg.fxy*ex*b;
   I dg=(2*fg.gxx*ex+fg.gxy*ey)*a+fg.gxy*ex*b;
   I Jx=f.fx*a+f.fy*b,Jy=f.gx*a+f.gy*b;
   if(i==4)Jx=Jx+4*xi*I(t,t+h)*(1-I(t,t+h));
   I bx=d*df+dd*Jx, by=d*dg+dd*Jy;
   if(i==1){
    bx=bx+bias+f.fx*ex+f.fy*ey+fg.fxx*sq(ex)+fg.fxy*ex*ey;
    by=by+f.gx*ex+f.gy*ey+fg.gxx*sq(ex)+fg.gxy*ex*ey;
   }
   n=nextR(z[i].r,lambda,errs[i]+I(h)*en(bx,by));
  }
  z[i]=Ball(val(x[i],1),val(y[i],1));
  z[i].r=(I(z[i].r)+n).r;
 }
 return true;
}
template<int count> bool flow(Dvec& a,I d,int start,int end,int steps,double& xmin){
 demand((steps&(steps-1))==0,"dyadic mesh");
 double h=1./steps;
 for(int i=0;i<steps;i++){
  double s=start+(end-start)*h*i,ds=(end-start)*h;
  if(!step<count>(a,d,i*h,h,s,ds,xmin))return false;
 }
 return true;
}
Ball init;
Point cold,warm;
void setup(){
 cold=strong(1);warm=strong(0);
 Dvec a{};a[0]=Ball(cold.x,cold.y);
 double low=1e6;
 demand(flow<1>(a,I(1)/5,1,0,128,low),"rise");
 cout<<"rise "<<a[0].box()<<endl;
 demand(flow<1>(a,I(39)/100,0,0,128,low),"hold");
 init=a[0];
 Point z=init.box();double r=distance(z,warm,0);
 cout<<"initial "<<z<<" q "<<Q(z.x,0)<<" ellipse "<<r<<endl;
 I err=sym((I(1)/2000).r);
 demand(distance({z.x+err,z.y+err},warm,0)<dec(.122).l,"warm basin");
 demand(Q(z.x+err,0).r<Q(warm.x,0).l&&r<dec(.120).l,"weakened");
 a[0]=Ball(cold.x,cold.y+6);
 low=1e6;
 demand(flow<1>(a,I(2)/5,1,1,512,low),"return comparison");
 z=a[0].box();
 cout<<"bounding trajectory x floor "<<low<<" end "<<z<<endl;
 demand(low>dec(.0248).r&&z.x.r<dec(.036).l&&z.x.r<cold.x.l&&z.y.l>N(z.x,1).r,"comparison turn");
}
double hdmin=1e6,hxmin=1e6,hymin=1e6,hnmax=-1e6;
I probe(I d,bool show=true){
 Dvec a{};
 a[0]=init;a[0].r=(I(init.r)+en(sym(initial),sym(initial))).r;a[1]=Ball(0,0);a[2]=Ball(1,0);a[3]=Ball(0,1);a[4]=Ball(0,0);
 double low=1e6;
 demand(flow<5>(a,d,0,1,128,low),"probe");
 Point b=a[0].box();
 demand(b.y.l>1.5&&b.y.r<2.7&&b.x.l>-.8&&b.x.r<cold.x.l,"derivative domain");
 I c=sep(b.y);
 Field w(c,b.y,1);
 I slope=w.f/w.g;
 if(show)cout<<"duration "<<d<<" endpoint "<<b<<" signed "<<b.x-c<<" slope "<<slope<<endl;
 I hd;
 for(int i=1;i<5;i++){
  Point v=a[i].box();I r=v.x-slope*v.y;
  if(i==1)hdmin=min(hdmin,r.l);if(i==2)hxmin=min(hxmin,r.l);
  if(i==3)hymin=min(hymin,r.l);if(i==4)hnmax=max(hnmax,r.r);
  if(show)cout<<"partial "<<i<<" "<<r;
  if(i==1)hd=r;else if(show&&hd.l>0)cout<<" threshold partial "<<-r/hd;
  if(show)cout<<endl;
 }
 return hd;
}
long long stepsUsed=0;
int yes=0,no=0;
double smallest=1e6;
int decide(I d,bool verbose=false){
 Dvec a{};a[0]=init;a[0].r=(I(init.r)+en(sym(initial),sym(initial))).r;
 double low=1e6;
 int steps=64;while(steps<96*d.r)steps*=2;
 if(!flow<1>(a,d,0,1,steps,low))return 0;
 stepsUsed+=steps;
 Point z=a[0].box();
 if(distance(z,cold,1)<rad.l)return 1;
 if(verbose) cout<<"box "<<z<<" R "<<distance(z,cold,1)<<endl;
 if(z.y.l<=1.5||z.y.r>=2.7||z.x.l<=-.8||(z.x.r>=cold.x.l&&(z.x.r>=.4||z.y.l<=1.75)))return 0;
 I loss=z.x-sep(z.y);
 if(verbose)cout<<"test "<<d<<" gap "<<loss<<endl;
 return loss.l>0?1:loss.r<0?-1:0;
}
void cover(double a,double b,int sign){
 int s=decide(I(a,b));
 if(s==sign){if(s<0)no++;else yes++;smallest=min(smallest,b-a);return;}
 if(s==-sign||b-a<1e-12){cout<<"failed "<<a<<" "<<b<<" direction "<<s<<endl;decide(I(a,b),true);std::exit(2);}
 double mid=.5*(a+b);cover(a,mid,sign);cover(mid,b,sign);
}


double critical(int thousand){
 I level=I(thousand)/1000;center=level.mid();fresh=(level-center).mag();initial=0;
 double a=.17,b=.29;
 demand(decide(a)==-1&&decide(b)==1,"bisect start");
 while(b-a>2e-10){
  double t=(a+b)/2;
  int s=decide(t);
  if(s<0)a=t;else if(s>0)b=t;
  else{
   double lo=t-8e-11,hi=t+8e-11;
   demand(decide(lo)==-1&&decide(hi)==1,"tight bracket");
   a=lo;b=hi;break;
  }
 }
 cout<<"critical "<<level<<" time "<<I(a,b)<<" contrast rate "<<I(1926)/10000/I(a,b)<<" hosing rate "<<I(24)/1000/I(a,b)<<endl;
 if(thousand==0)probe(I(a,b));
 return (a+b)/2;
}
void sweep(int j){
 I I0=I(j)/2000,I1=I(j+1)/2000;
 center=I( I0.l,I1.r).mid();
 fresh=(I((I(I0.l,I1.r)-center).mag())+I(1)/10000).r;
 double pilot=.224+6.93*center+158*center*center;
 double a=pilot-.017,b=pilot+.020;
 cout<<"anomaly "<<I(I0.l,I1.r)<<" duration "<<a<<" "<<b<<endl;
 for(int i=0;i<64;i++)probe(I(a)+(I(b)-a)*I(i,i+1)/64,false);
 cout<<"derivative limits "<<hdmin<<" "<<hxmin<<" "<<hymin<<" "<<hnmax<<endl;
 demand(hdmin>dec(.56788).r&&hxmin>dec(2.45105).r&&hymin>dec(1.57046).r&&hnmax<dec(-6.94719).l,"positive crossing");
 cover(0,a,-1);cover(b,5,1);
 cout<<"cumulative off "<<no<<" on "<<yes<<" steps "<<stepsUsed<<" smallest "<<smallest<<endl;
}
int main(){
 demand(FLT_EVAL_METHOD==0 && std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits==53 && std::fegetround()==FE_TONEAREST,"IEEE rounding");
 cout<<std::setprecision(16)<<"warm "<<strong(0)<<" cold "<<strong(1)<<endl;
 sepbuild();setup();for(int j=-5;j<=5;j++)critical(j); 
 fresh=dec(.0051).r;ellipse();initial=dec(.0005).r;for(int j=-10;j<10;j++)sweep(j);
}
