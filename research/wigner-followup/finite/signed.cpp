#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <cfenv>
#include <iostream>
#include <iomanip>
#include <vector>
#include <array>
#include <map>
#include <algorithm>
#include <limits>
#include <gmp.h>
#include <xmmintrin.h>
// MPFR 4 public ABI declarations, matching installed libmpfr.so.6 (headers not installed in this image).
extern "C" {
 typedef long mpfr_prec_t; typedef long mpfr_exp_t; typedef int mpfr_sign_t;
 typedef struct {mpfr_prec_t _mpfr_prec;mpfr_sign_t _mpfr_sign;mpfr_exp_t _mpfr_exp;mp_limb_t *_mpfr_d;} __mpfr_struct;
 typedef __mpfr_struct mpfr_t[1]; typedef __mpfr_struct* mpfr_ptr;typedef const __mpfr_struct* mpfr_srcptr;
 typedef enum {MPFR_RNDN=0,MPFR_RNDZ=1,MPFR_RNDU=2,MPFR_RNDD=3,MPFR_RNDA=4} mpfr_rnd_t;
 void mpfr_init2(mpfr_ptr,mpfr_prec_t);void mpfr_clear(mpfr_ptr);int mpfr_set_d(mpfr_ptr,double,mpfr_rnd_t);double mpfr_get_d(mpfr_srcptr,mpfr_rnd_t);
 int mpfr_set_str(mpfr_ptr,const char*,int,mpfr_rnd_t);int mpfr_exp(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);int mpfr_erfc(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);int mpfr_sqrt(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t);int mpfr_pow(mpfr_ptr,mpfr_srcptr,mpfr_srcptr,mpfr_rnd_t);int mpfr_const_pi(mpfr_ptr,mpfr_rnd_t);int mpfr_div(mpfr_ptr,mpfr_srcptr,mpfr_srcptr,mpfr_rnd_t);const char* mpfr_get_version();
}
mpfr_t X,Y,Z;
const double INF=std::numeric_limits<double>::infinity();
inline double dn(double v){assert(std::isfinite(v));return std::nextafter(v,-INF);} inline double up(double v){assert(std::isfinite(v));return std::nextafter(v,INF);}
struct I {double l,h;I(double a=0):l(a),h(a){} I(double a,double b):l(a),h(b){assert(std::isfinite(l)&&std::isfinite(h)&&l<=h);}};
inline I operator+(I a,I b){return {dn(a.l+b.l),up(a.h+b.h)};}
inline I operator-(I a){return {-a.h,-a.l};}
inline I operator-(I a,I b){return a+(-b);}
inline I operator*(I a,I b){double w[]={a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h};return {dn(*std::min_element(w,w+4)),up(*std::max_element(w,w+4))};}
inline I operator/(I a,I b){assert(b.l>0||b.h<0);return a*I(dn(1/b.h),up(1/b.l));}
inline I sq(I a){if(a.l>=0)return {std::max(0.,dn(a.l*a.l)),up(a.h*a.h)};if(a.h<=0)return sq(-a);return {0.,up(std::max(a.l*a.l,a.h*a.h))};}
inline I ab(I a){return {a.l>=0?a.l:(a.h<=0?-a.h:0),std::max(std::abs(a.l),std::abs(a.h))};}
inline I pos(I a){return {std::max(0.,a.l),std::max(0.,a.h)};}
inline double t1(double a,int (*fn)(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t),mpfr_rnd_t r){assert(std::isfinite(a));mpfr_set_d(X,a,MPFR_RNDN);fn(Z,X,r);return mpfr_get_d(Z,r);}
inline I ex(I a){return {t1(a.l,mpfr_exp,MPFR_RNDD),t1(a.h,mpfr_exp,MPFR_RNDU)};}
inline I ec(I a){return {t1(a.h,mpfr_erfc,MPFR_RNDD),t1(a.l,mpfr_erfc,MPFR_RNDU)};}
inline I rt(I a){assert(a.l>=0);return {t1(a.l,mpfr_sqrt,MPFR_RNDD),t1(a.h,mpfr_sqrt,MPFR_RNDU)};}
inline double p1(double a,double b,mpfr_rnd_t r){mpfr_set_d(X,a,MPFR_RNDN);mpfr_set_d(Y,b,MPFR_RNDN);mpfr_pow(Z,X,Y,r);return mpfr_get_d(Z,r);}
inline I pwf(I a,I b){assert(a.l>0);double lo=INF,hi=-INF;for(double x:{a.l,a.h})for(double y:{b.l,b.h}){lo=std::min(lo,p1(x,y,MPFR_RNDD));hi=std::max(hi,p1(x,y,MPFR_RNDU));}return {lo,hi};}
I rat(){std::string a,b;std::cin>>a>>b;assert(std::cin); // all input numerator/denominator integers <2^96, exact MPFR set
 auto calc=[&](mpfr_rnd_t r){assert(mpfr_set_str(X,a.c_str(),10,MPFR_RNDN)==0);assert(mpfr_set_str(Y,b.c_str(),10,MPFR_RNDN)==0);mpfr_div(Z,X,Y,r);return mpfr_get_d(Z,r);};return {calc(MPFR_RNDD),calc(MPFR_RNDU)};}
struct A {I v,d,dd; A(I a=I(0)):v(a),d(0),dd(0){}A(I a,I b,I c):v(a),d(b),dd(c){}};
inline A operator+(A a,A b){return {a.v+b.v,a.d+b.d,a.dd+b.dd};} inline A operator-(A a){return {-a.v,-a.d,-a.dd};} inline A operator-(A a,A b){return a+(-b);}
inline A operator*(A a,A b){return {a.v*b.v,a.d*b.v+a.v*b.d,a.dd*b.v+I(2)*a.d*b.d+a.v*b.dd};}
inline A inv(A a){I z=I(1)/a.v;return {z,-a.d*sq(z),(I(2)*sq(a.d)*z-a.dd)*sq(z)};} inline A operator/(A a,A b){return a*inv(b);}
inline A ae(A a){I y=ex(a.v);return {y,y*a.d,y*(a.dd+sq(a.d))};}
inline A ar(A a){I y=rt(a.v);return {y,a.d/(I(2)*y),a.dd/(I(2)*y)-sq(a.d)/(I(4)*y*a.v)};}
struct Term{I c,x,s;};struct PolyTerm{I c0,c1,x;};std::vector<Term> Dterm,Kterm,Eterm,Wterm,Jterm;std::vector<PolyTerm>Mterm;I pi,sqrtpi,eps,tau,power,eta,mu,n,T0,Torigin,c1,cl,K0,w0;
A gaussian(Term t,I r){I y=t.c*ex(-t.x*sq(r));I d=-I(2)*t.x*r;return {y,y*d,y*(sq(d)-I(2)*t.x)};}
A erfc_term(Term t,I r){I W=ec(t.s*r),W1=-I(2)*t.s/sqrtpi*ex(-t.x*sq(r)),W2=-I(2)*t.x*r*W1;return A(t.c)*A(W,W1,W2);}
A coul(Term t,I r){return erfc_term(t,r)/A(r,I(1),I(0));}
struct Eval{std::array<I,3> val;std::array<double,3> m2;};
Eval calc_r(I r,bool needD){A R(r,I(1),I(0));I uv=pwf(r/tau,power);A u(uv,power*uv/r,power*(power-I(1))*uv/sq(r));A aa=A(I(1)-eta)*ae(-u),bb=A(eta)*ae(-A(mu)*R*R),Kb=aa+bb;A K;for(auto t:Kterm)K=K+gaussian(t,r);Eval e;e.val[0]=(Kb-K).v;e.val[1]=(Kb+K).v;e.m2[0]=e.m2[1]=(ab(Kb.dd)+ab(K.dd)).h;
 if(needD){A root=ar(A(I(1))+Kb),g=inv(root),phi=Kb/(root*(root+A(I(1)))),root4=ar(root),phi4=Kb/(root4*(root4+A(I(1)))*(root+A(I(1)))),loss=A(I(2)*eps*n*T0)*phi4-A(eps*Torigin)*phi,D,M;for(auto t:Dterm)D=D+coul(t,r);for(auto t:Mterm)M=M+(A(t.c0)+A(t.c1)*R*R)*gaussian({I(1),t.x,I(0)},r);
  A gm=g*M,hA=aa*A(sq(power))*(u*u-u)/(R*R*(A(I(1))+Kb)),hB=bb*(A(I(4)*sq(mu))*R*R-A(I(4)*mu))/(A(I(1))+Kb);I c2=sq(eps)/I(4);e.val[2]=D.v-loss.v-eps*pos(gm.v)-c2*(pos(hA.v)+pos(hB.v));e.m2[2]=(ab(D.dd)+ab(loss.dd)+eps*ab(gm.dd)+c2*(ab(hA.dd)+ab(hB.dd))).h;
 }else{e.val[2]=I(0);e.m2[2]=0;}return e;}
Eval calc_q(I r){A R(r,I(1),I(0)),E,W,J;for(auto t:Eterm)E=E+erfc_term(t,r);for(auto t:Wterm)W=W+gaussian(t,r);for(auto t:Jterm)J=J+gaussian(t,r);A F=A(I(2)*pi)*E*W*W-R*R*R*J*J;return {{E.v,W.v,F.v},{ab(E.dd).h,ab(W.dd).h,ab(F.dd).h}};}
void dump(const char* s,I x){std::cout<<s<<" ["<<std::setprecision(17)<<x.l<<","<<x.h<<"]\n";}
void require(const char* s,bool x){std::cout<<s<<" "<<(x?"PASS":"FAIL")<<std::endl;if(!x)std::exit(2);}
int mode=0;std::map<double,Eval>nodes;long long ncells=0,ntests=0;int md=0;std::array<double,3> mins{INF,INF,INF};
Eval calc(I x){return mode==2?calc_q(x):calc_r(x,mode==1);}
Eval node(double x){auto it=nodes.find(x);if(it!=nodes.end())return it->second;auto e=calc(I(x));nodes.insert({x,e});return e;}
void reset(int m){mode=m;nodes.clear();ncells=ntests=0;md=0;mins={INF,INF,INF};}
void record(std::array<double,3> b,int depth){++ncells;md=std::max(md,depth);for(int i=0;i<3;i++)mins[i]=std::min(mins[i],b[i]);}
bool good(std::array<double,3> v){return mode==2?v[0]>0&&v[1]>0&&v[2]>=0:v[0]>=0&&v[1]>=0&&v[2]>=0;}
void recurse(double l,double h,int depth){++ntests;double mid=l+(h-l)/2;assert(l<mid&&mid<h);Eval box=calc(I(l,h));std::array<double,3> z;for(int i=0;i<3;i++)z[i]=box.val[i].l;if(good(z)){record(z,depth);return;}Eval le=node(l),he=node(h);I q=sq(I(h)-I(l))/I(8);for(int i=0;i<3;i++)z[i]=(I(std::min(le.val[i].l,he.val[i].l))-q*I(box.m2[i])).l;if(mode==0)z[2]=0; // no D obligation in this mode
 if(good(z)){record(z,depth);return;}if(depth>=31){std::cerr<<"failed depth mode "<<mode<<" r "<<std::setprecision(17)<<l<<" "<<h<<" bounds "<<z[0]<<" "<<z[1]<<" "<<z[2]<<"\n";exit(3);}recurse(l,mid,depth+1);recurse(mid,h,depth+1);}
void mesh(double lo,double hi,int k,int m){reset(m);for(int j=0;j<k;j++){double l=lo+(hi-lo)*j/k,h=(j==k-1?hi:lo+(hi-lo)*(j+1)/k);recurse(l,h,0);if(j%10==9)std::cout<<"mesh mode "<<m<<" to "<<h<<" cells "<<ncells<<" tests "<<ntests<<" depth "<<md<<" minimum "<<mins[0]<<" "<<mins[1]<<" "<<mins[2]<<std::endl;}std::cout<<"ALL MODE "<<m<<" PASS cells "<<ncells<<" tests "<<ntests<<" depth "<<md<<" minimum "<<mins[0]<<" "<<mins[1]<<" "<<mins[2]<<std::endl;}
int main(int argc,char**argv){assert(std::fegetround()==FE_TONEAREST&&std::numeric_limits<double>::is_iec559&&std::numeric_limits<double>::has_denorm==std::denorm_present);assert((_mm_getcsr() & ((1u<<15)|(1u<<6)))==0);volatile double normal=std::numeric_limits<double>::min(),half=.5,sub=std::numeric_limits<double>::denorm_min(),two=2.;volatile double a_probe=normal*half,b_probe=sub*two;assert(a_probe>0&&a_probe==std::ldexp(1.,-1023)&&b_probe>sub&&b_probe==std::ldexp(1.,-1073));std::cout<<"gradual underflow MXCSR "<<std::hex<<_mm_getcsr()<<std::dec<<" PASS\n";mpfr_init2(X,128);mpfr_init2(Y,128);mpfr_init2(Z,128);std::cout<<"MPFR "<<mpfr_get_version()<<" directed, binary64 nextafter\n";mpfr_const_pi(Z,MPFR_RNDD);double pl=mpfr_get_d(Z,MPFR_RNDD);mpfr_const_pi(Z,MPFR_RNDU);pi=I(pl,mpfr_get_d(Z,MPFR_RNDU));sqrtpi=rt(pi);n=I(1)/pi;
 int na,nb,nc,nd;std::cin>>na>>nb>>nc>>nd;assert(na>0&&nb>0&&nc>0&&nd>0);std::vector<I>a(na),b(nb),c(nc),d(nd),p(na),o(nb),l(nc),t(nd);for(auto *v:{&a,&b,&c,&d,&p,&o,&l,&t})for(auto &x:*v)x=rat();eps=rat();tau=rat();power=rat();eta=rat();mu=rat();assert(eps.l>0&&tau.l>0&&power.l>2&&eta.l>0&&eta.h<1&&mu.l>0);
 // Signed radial split: alpha_i and p_i are the actual erfc coefficients.
 I Dh;
 for(int i=0;i<na;i++){
   I x=a[i],v=p[i];
   Dterm.push_back({v,x,rt(x)});
   w0=w0+v*I(2)*rt(x/pi);
   Dh=Dh+v/rt(x);
   I y=I(1)/(I(4)*x);
   Eterm.push_back({v,y,rt(y)});
 }
 Dh=I(2)*sqrtpi*Dh;
 for(int i=0;i<nb;i++)for(int j=i;j<nb;j++){I x=b[i]*b[j]/(b[i]+b[j]);I v=o[i]*o[j]*I(i==j?1:2)*x/pi;Kterm.push_back({v,x,rt(x)});K0=K0+v;}
 for(int i=0;i<nb;i++){I x=I(1)/(I(4)*b[i]);Wterm.push_back({o[i],x,rt(x)});}
 for(int i=0;i<nc;i++){I x=I(1)/(I(4)*c[i]);Jterm.push_back({l[i],x,rt(x)});I v=l[i]*I(4)*sq(c[i])/pi;Mterm.push_back({v,-v*c[i],c[i]});}
 for(int i=0;i<nd;i++){assert(t[i].l>=0);T0=T0+t[i];Torigin=Torigin+t[i]*d[i]/pi;Mterm.push_back({t[i]*d[i]/pi,I(0),d[i]});}
 I coeff=I(2)*n*T0-Torigin;require("sqrt compensation concavity sign",(I(5)*n*T0/I(6)-Torigin).l>=0);require("prior loss coefficient nonnegative",coeff.l>=0);dump("T origin",Torigin);c1=eps*coeff;cl=-w0/I(2)-n*Dh/I(2);dump("cl",cl);dump("T0",T0);dump("K0",K0);require("K0<=1 and T0>=0",K0.h<=1&&K0.l>=0&&T0.l>=0);
 const double r0=.0001,ra=1./16384,R=argc>1?std::stod(argv[1]):12.,Q=45.;assert(R>=10&&R<=16);I rr(ra),r0i(r0),Ri(R),Qi(Q);I K2,M4;
 for(auto z:Kterm){K2=K2-I(2)*z.c*z.x;I Xv=z.x*sq(rr);M4=M4+ab(z.c)*sq(z.x)*(I(16)*sq(Xv)+I(48)*Xv+I(12));}
 I kb0=(I(1)-eta)*pwf(rr,power-I(2))/pwf(tau,power)+eta*mu;I coef=K2/I(2)+sq(rr)*M4/I(24)+kb0;require("K upper near zero",(I(1)-K0-pos(coef)*sq(rr)).l>=0);require("K nonnegative near zero",(K0-ab(K2)*sq(rr)/I(2)-M4*sq(sq(rr))/I(24)).l>=0);
 I u0=pwf(r0i/tau,power);require("no curvature below r0",u0.h<1&&(mu*sq(r0i)).h<=1);I Mmax;for(auto z:Mterm)Mmax=Mmax+ab(z.c0)+ab(z.c1)*sq(r0i);I near=I(1)/r0i-w0-c1*(I(1)-I(1)/rt(I(2)))-eps*Mmax;dump("near D-P",near);require("D>=P below r0",near.l>=0);
 // M=L+T nonpositive beyond R by slowest negative r² prefactor; divide through by r²exp(-c0 r²) and all remaining upper terms decrease.
 I c0=c.front(),leadM=l.front()*I(4)*sq(c0)*c0/pi;require("leading M coefficient positive",leadM.l>0);I mrat=l.front()*I(4)*sq(c0)/(pi*sq(Ri));for(int i=1;i<nc;i++){require("M L exponent",c[i].l>c0.h);mrat=mrat+ab(l[i])*I(4)*sq(c[i])/pi*(I(1)/sq(Ri)+c[i])*ex(-(c[i]-c0)*sq(Ri));}for(int i=0;i<nd;i++){require("M T exponent",d[i].l>c0.h);mrat=mrat+t[i]*d[i]/(pi*sq(Ri))*ex(-(d[i]-c0)*sq(Ri));}dump("M tail ratio",mrat/leadM);require("M tail nonpositive",(leadM-mrat).l>=0);
 auto lead=Dterm.front();require("leading D coefficient positive",lead.c.l>0);I a0=lead.x;I C=lead.c/(sqrtpi*(lead.s+I(1)/(I(2)*lead.s*sq(Ri))));I ratios;
 for(size_t k=1;k<Dterm.size();k++){auto z=Dterm[k];require("D exponent order",z.x.l>a0.h);ratios=ratios+ab(z.c)/(sqrtpi*z.s*C)*ex(-(z.x-a0)*sq(Ri));}I uR=pwf(Ri/tau,power);require("mu tail exponent",((mu-a0)*sq(Ri)).l>2);require("superGaussian monotonicity",(power*uR-I(2)*a0*sq(Ri)-I(2)*power-I(2)).l>0);
 ratios=ratios+c1/(I(2)*C)*sq(Ri)*((I(1)-eta)*ex(-uR+a0*sq(Ri))+eta*ex(-(mu-a0)*sq(Ri)))+sq(eps)/(I(4)*C)*((I(1)-eta)*sq(power)*sq(uR)*ex(-uR+a0*sq(Ri))+eta*I(4)*sq(mu)*sq(sq(Ri))*ex(-(mu-a0)*sq(Ri)));dump("D tail ratio",ratios);require("D tail",ratios.h<=1);I kr;for(auto z:Kterm){require("K tail exponent",z.x.l>mu.h);kr=kr+ab(z.c)/eta*ex(-(z.x-mu)*sq(Ri));}dump("K tail ratio",kr);require("K tail",kr.h<=1);
 // q>=Q: Mills leading E bound and all slower e^{-xq²} ratios. Last alpha is largest, last b largest, last c largest.
 auto E0=Eterm.back(),W0=Wterm.back(),J0=Jterm.back();require("E and W leading positive",E0.c.l>0&&W0.c.l>0);I CE=E0.c/(sqrtpi*(E0.s+I(1)/(I(2)*E0.s*sq(Qi))));I rE,rW,BJ;
 for(size_t i=0;i+1<Eterm.size();i++){auto z=Eterm[i];require("E tail exponent",z.x.l>E0.x.h);rE=rE+ab(z.c)/(sqrtpi*z.s*CE)*ex(-(z.x-E0.x)*sq(Qi));}
 for(size_t i=0;i+1<Wterm.size();i++){auto z=Wterm[i];require("W tail exponent",z.x.l>W0.x.h);rW=rW+ab(z.c)/W0.c*ex(-(z.x-W0.x)*sq(Qi));}
 for(size_t i=0;i+1<Jterm.size();i++){auto z=Jterm[i];require("J tail exponent",z.x.l>J0.x.h);BJ=BJ+ab(z.c)*ex(-(z.x-J0.x)*sq(Qi));}BJ=BJ+ab(J0.c);
 dump("E tail deficit",rE);dump("W tail deficit",rW);require("E and W tail positive",rE.h<1&&rW.h<1);I gap=I(2)*J0.x-E0.x-I(2)*W0.x;require("q tail monotone",(gap*sq(Qi)).l>2);I qr=sq(sq(Qi))*sq(BJ)*ex(-gap*sq(Qi))/(I(2)*pi*CE*(I(1)-rE)*sq(W0.c)*sq(I(1)-rW));dump("momentum tail cost ratio",qr);require("momentum tail",qr.h<=1);
 mesh(ra,r0,5,0);mesh(r0,R,120,1);mesh(0,Q,180,2);std::cout<<"ALL RADII AND MOMENTA PASS\n";
 mpfr_clear(X);mpfr_clear(Y);mpfr_clear(Z);
}
