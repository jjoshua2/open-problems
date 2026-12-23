// C interface: batch evaluation, checks, and the all-electron / one-electron Metropolis run is left to the verifier.
#include <xmmintrin.h>
// subnormal numbers (tails of narrow Gaussians) are treated as zero inside the kernel: they cannot change a digit, and they are very slow
struct Ftz{unsigned o;Ftz(){o=_mm_getcsr();_mm_setcsr(o|0x8040);}~Ftz(){_mm_setcsr(o);}};
extern "C" {
int par_size(){return sizeof(Par);}
void setp(const void*q){memcpy(&par,q,sizeof(Par));kvinit();}
void logpsi(const double*x,int n,double*sg,double*la){Ftz ftz;for(int i=0;i<n;i++){double s,o;eval<vd,double>(x+(size_t)i*N*DIM,o,s);sg[i]=s;la[i]=o;}}
// k Metropolis steps of nc chains: disp (k,nc,N*DIM) unit displacements, logu (k,nc); A cell rows, Ai its inverse; acc (k,nc) accepted or not
void mrun(double*x,double*la,double step,const double*disp,const double*logu,int k,int nc,const double*A,const double*Ai,unsigned char*acc){Ftz ftz;
  double y[N*DIM];for(int c=0;c<nc;c++){double*X=x+(size_t)c*N*DIM,l=la[c];for(int t=0;t<k;t++){const double*d=disp+((size_t)t*nc+c)*N*DIM;
    for(int i=0;i<N;i++){double r[DIM],f[DIM];for(int q=0;q<DIM;q++)r[q]=X[i*DIM+q]+step*d[i*DIM+q];
      for(int q=0;q<DIM;q++){f[q]=0;for(int p=0;p<DIM;p++)f[q]+=r[p]*Ai[p*DIM+q];f[q]-=floor(f[q]);}
      for(int q=0;q<DIM;q++){r[q]=0;for(int p=0;p<DIM;p++)r[q]+=f[p]*A[p*DIM+q];y[i*DIM+q]=r[q];}}
    double s,o;eval<vd,double>(y,o,s);bool ok=logu[(size_t)t*nc+c]<2*(o-l);acc[(size_t)t*nc+c]=ok;if(ok){memcpy(X,y,sizeof y);l=o;}}la[c]=l;}}
// parts: lap log|psi|, |grad|^2, grad (N*DIM, order x0 y0 x1 ..)
void lapl(const double*x,int n,double*la,double*lap,double*g2,double*grad){Ftz ftz;static thread_local J o;for(int i=0;i<n;i++){double s;eval<P,J>(x+(size_t)i*N*DIM,o,s);la[i]=o.v;lap[i]=o.l;double t=0;for(int j=0;j<N;j++)for(int a=0;a<DIM;a++){double g=o.g[a*NP+j];t+=g*g;if(grad)grad[(size_t)i*N*DIM+j*DIM+a]=g;}g2[i]=t;}}
}
