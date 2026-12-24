#include <cstdint>
#include <cstring>
#include <string>
#include <limits>
#include <vector>
#include <array>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <cassert>
#include <unordered_map>
#include <omp.h>
using namespace std;
static int L,nf,np,Nsp,Nel,cap;
struct Hop {int j,s;};
struct PhHop {int j;double w;uint8_t site;};
static vector<int> states,idx,phcode,number;
static vector<vector<Hop>> hop;
static vector<vector<PhHop>> phhop;
static vector<int8_t> charge,doublon;
static unordered_map<int,int> phi;
int pc(int z){return __builtin_popcount((unsigned)z);}
void gen(int site,int rem,int code,int nt){
 if(site==L){phcode.push_back(code);number.push_back(nt);return;}
 for(int n=0;n<=rem;n++)gen(site+1,rem-n,code|(n<<(4*site)),nt+n);
}
extern "C" int init(int l,int ne,int m){
 L=l;nf=ne;cap=m;
 assert(L<=8 && (L<8 ? m<=15 : m<=7));states.clear();idx.assign(1<<L,-1);
 for(int i=0;i<(1<<L);i++)if(pc(i)==nf){idx[i]=states.size();states.push_back(i);}
 Nsp=states.size();Nel=Nsp*Nsp;
 hop.assign(Nsp,{});
 for(int i=0;i<Nsp;i++){
  int b=states[i];
  for(int k=0;k<L-1;k++){
   if(((b>>k)&1)==((b>>(k+1))&1))continue;
   hop[i].push_back({idx[b^(1<<k)^(1<<(k+1))],-1});
  }
 }
 phcode.clear();number.clear();gen(0,m,0,0);np=phcode.size();phi.clear();
 for(int i=0;i<np;i++)phi[phcode[i]]=i;
 phhop.assign(np,{});
 for(int i=0;i<np;i++){
   int c=phcode[i],nt=number[i];
   for(int site=0;site<L;site++){
    int n=(c>>(4*site))&15;
    if(n)phhop[i].push_back({phi.at(c-(1<<(4*site))),sqrt(double(n)),uint8_t(site)});
    if(nt<cap)phhop[i].push_back({phi.at(c+(1<<(4*site))),sqrt(double(n+1)),uint8_t(site)});
   }
 }
 charge.resize(size_t(Nel)*L);doublon.resize(Nel);
 for(int iu=0;iu<Nsp;iu++)for(int id=0;id<Nsp;id++){
    int i=iu*Nsp+id;int u=states[iu],d=states[id];doublon[i]=pc(u&d);
    for(int j=0;j<L;j++)charge[size_t(i)*L+j]=((u>>j)&1)+((d>>j)&1)-1;
 }
 cerr<<"L "<<L<<" nf "<<nf<<" cap "<<cap<<" electron dim "<<Nel<<" phonon dim "<<np<<" total "<<Nel*np<<endl;
 return Nel*np;
}
extern "C" int nphon(){return np;}
extern "C" void phonon_codes(int* out){copy(phcode.begin(),phcode.end(),out);}
extern "C" void apply(const double* in,double* out,double U,double w,double g){
 // b_i = a_i - g/w, so shifted H=H_Hubbard+w a†a+g(n_i-1)(a+a†)+g²/w*(L-2Ne).
 double offset=(L-4*nf)*g*g/w;
 #pragma omp parallel for schedule(static)
 for(int i=0;i<Nel;i++){
   auto* src=in+size_t(i)*np;auto* dst=out+size_t(i)*np;auto* c=charge.data()+size_t(i)*L;
   int iu=i/Nsp,id=i%Nsp;
   double diag=U*doublon[i]+offset;
   for(int p=0;p<np;p++){
     double s=(diag+w*number[p])*src[p];
     for(const auto& h:phhop[p])if(c[h.site])s+=g*c[h.site]*h.w*src[h.j];
     dst[p]=s;
   }
   for(auto h:hop[iu]){
    auto* r=in+size_t(h.j*Nsp+id)*np;
    for(int p=0;p<np;p++)dst[p]+=h.s*r[p];
   }
   for(auto h:hop[id]){
    auto* r=in+size_t(iu*Nsp+h.j)*np;
    for(int p=0;p<np;p++)dst[p]+=h.s*r[p];
   }
 }
}

using i128=__int128_t;
static string decimal(i128 x){
 bool neg=x<0;if(neg)x=-x;
 string s; do{s.push_back(char('0'+x%10));x/=10;}while(x);
 if(neg)s.push_back('-');reverse(s.begin(),s.end());return s;
}
extern "C" int exact_rayleigh(const int64_t* amp,int U4,int w4,int g4,int offset4,char* en,char* nn,int buflen){
 // Fixed integer amplitudes in (a^dagger)^n |0> basis (not normalized number basis).
 // Guard the range before computing factorials or signed absolute values.
 if(cap<0 || cap>7 || L<1 || L>8 || U4 < -10000 || U4 > 10000 ||
    w4 < -10000 || w4 > 10000 || g4 < -10000 || g4 > 10000 ||
    offset4 < -10000 || offset4 > 10000)return 0;
 vector<int64_t> F(np,1);
 for(int p=0;p<np;p++)for(int j=0;j<L;j++){
    int n=(phcode[p]>>(4*j))&15; for(int k=2;k<=n;k++)F[p]*=k;
 }
 int64_t maxamp=0,maxF=0; for(size_t i=0;i<size_t(Nel)*np;i++){
   if(amp[i] < -10000000000LL || amp[i] > 10000000000LL)return 0;
   maxamp=max(maxamp,int64_t(llabs(amp[i])));
 }
 for(auto f:F)maxF=max(maxF,f);
 // Conservative worst-case absolute numerator with all directed bonds, even if all contributions same sign.
 i128 term_bound=i128(maxamp)*maxamp*maxF*(i128(abs(U4))*L+i128(abs(w4))*cap+abs(offset4)+16*L+2*L*abs(g4));
 // max known input guard prevents overflow evaluating term_bound; check total against 2^126.
 i128 lim=i128(1)<<126;
 if(term_bound<=0 || term_bound>lim/(i128(Nel)*np))return 0;
 if(i128(maxamp)*maxamp*maxF>lim/(4*i128(Nel)*np))return 0;
 i128 E=0,N=0;
 #pragma omp parallel for reduction(+:E,N) schedule(static)
 for(int i=0;i<Nel;i++){
   auto* src=amp+size_t(i)*np; auto* ch=charge.data()+size_t(i)*L;
   int iu=i/Nsp,id=i%Nsp;
   for(int p=0;p<np;p++){
     i128 a=src[p],f=F[p];
     N+=a*a*f;
     E+=a*a*f*(U4*doublon[i]+offset4+w4*number[p]);
     for(auto h:phhop[p])if(number[h.j]>number[p]&&ch[h.site]){
       // Only upward links, include reverse via factor 2; <p+e_i|a_i^dag|p>=F_(p+e_i).
       E+=2*i128(g4)*ch[h.site]*a*src[h.j]*F[h.j];
     }
   }
   for(auto h:hop[iu]){
     auto* r=amp+size_t(h.j*Nsp+id)*np;
     for(int p=0;p<np;p++)E+=i128(4)*h.s*src[p]*r[p]*F[p];
   }
   for(auto h:hop[id]){
     auto* r=amp+size_t(iu*Nsp+h.j)*np;
     for(int p=0;p<np;p++)E+=i128(4)*h.s*src[p]*r[p]*F[p];
   }
 }
 if(N<=0)return 0;
 string ee=decimal(E),nnn=decimal(4*N);
 if(ee.size()>=size_t(buflen)||nnn.size()>=size_t(buflen))return 0;
 strcpy(en,ee.c_str());strcpy(nn,nnn.c_str());
 return 1;
}
