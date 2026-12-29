// QMBL host adapter for the frozen signed spin polynomial. Stateless per row.
// The only persistent inputs are immutable checkpoint data after qmbl_init.
#include <cstdint>
#include <cstdio>
#include "../sp/mix.cpp"
namespace {
int sites=0, bonds=0, left_[192],right_[192];
double response_mix[3],terms[192],coeff[4],coupling[192],pairing[96*96];

template<int n>
void make_blocks(State& s) {
    // In-place Gauss-Jordan inverse with partial pivoting. When rows are
    // permuted, undo the permutation on the inverse's columns using order.
    constexpr int N=2*n;
    const auto &f=s.L.f;
    alignas(64) double D[n][n], A[n][n], B[n][n];
    int order[n];
    for(int i=0;i<n;i++) {
        order[i]=i;
        for(int j=0;j<n;j++) {
            D[i][j]=f[s.up[i]*N+s.dn[j]];
            A[i][j]=f[s.up[i]*N+s.up[j]];
        }
    }
    s.lg=0; s.sg=1;
    for(int k=0;k<n;k++) {
        int p=k;
        for(int i=k+1;i<n;i++) if(std::abs(D[i][k])>std::abs(D[p][k])) p=i;
        if(p!=k) {
            std::swap(order[k],order[p]); s.sg=-s.sg;
            for(int j=0;j<n;j++) std::swap(D[k][j],D[p][j]);
        }
        double r=D[k][k];
        s.lg+=std::log(std::abs(r));
        if(r<0) s.sg=-s.sg;
        double b=1./r;
        D[k][k]=1.;
        for(int j=0;j<n;j++) D[k][j]*=b;
        for(int i=0;i<n;i++) if(i!=k) {
            double v=D[i][k];
            D[i][k]=0.;
            #pragma omp simd
            for(int j=0;j<n;j++) D[i][j]-=v*D[k][j];
        }
    }
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) B[i][order[j]]=D[i][j];
    for(int i=0;i<n;i++){
        alignas(64) double X[n]={},V[n],Y[n]={};
        const double *row=f+s.dn[i]*N;
        for(int j=0;j<n;j++) V[j]=row[s.up[j]];
        for(int k=0;k<n;k++){
            double v=row[s.dn[k]];
            for(int j=0;j<n;j++) X[j]+=v*B[k][j];
        }
        for(int k=0;k<n;k++){
            double v=X[k],u=B[i][k];
            for(int j=0;j<n;j++) {
                V[j]-=v*A[k][j];
                Y[j]+=u*A[k][j];
            }
        }
        double *m=s.M.data()+2*i*N;
        for(int j=0;j<n;j++) {
            m[2*j]=X[j]; m[2*j+1]=V[j];
            m[N+2*j]=-B[i][j]; m[N+2*j+1]=Y[j];
        }
    }
}

template<int N>
void batch(const int8_t *x,int count,double *re,double *im) {
    const Lat lat{N,N/2,bonds,left_,right_,coupling,pairing};
    const Par2 p{coeff[0],coeff[1],1.,coeff[2],coeff[3],0.,1.};
    #pragma omp parallel if(count>=32)
    {
        State s(lat);
        vector<double> dummy;
        double stats[7]={};
        #pragma omp for schedule(static)
        for(int b=0;b<count;b++) {
            const int8_t *y=x+size_t(b)*N;
            int a=0,d=0,parity=0;
            re[b]=im[b]=NAN;
            for(int i=0;i<N;i++) {
                s.spin[i]=y[i];
                if (y[i]==1 && a<N/2) {s.up[a]=i; s.slot[i]=a++; parity+=i;}
                else if(y[i]==-1 && d<N/2) {s.dn[d]=i; s.slot[i]=d++;}
            }
            if(a!=N/2 || d!=N/2) continue;
            make_blocks<N/2>(s);
            auto o=evaluate_all(s);
            // Use the same rank-one recovery as the sampler. Guard the host
            // inverse separately for displacements invisible on sparse bonds.
            for(int i=0;i<N/2;i++)
                for(int j=0;j<N/2;j++)
                    if(std::abs(s.M[(2*i+1)*N+2*j])>1e5) o.R=INFINITY;
            double U;
            double V=moment(s,{nullptr,nullptr},dummy,p,o,stats,U);
            double F=response_mix[0]*(1-p.t*U+p.s*V)+response_mix[1]+response_mix[2]*V;
            for(int k=0;k<bonds;k++){
                int i=left_[k],j=right_[k];
                double z=.25;
                if(s.spin[i]!=s.spin[j]){
                    if(s.spin[i]<0) std::swap(i,j);
                    z=-.25+.5*s.ratio(i,j);
                }
                F+=terms[k]*z;
            }
            re[b]=s.lg+std::log(std::abs(F));
            im[b]=((parity+(s.sg<0)+(F<0))&1)?std::acos(-1.):0.;
        }
    }
}
}
extern "C" int qmbl_init(const char *path){
    FILE *f=std::fopen(path,"rb");
    if(!f) return 1;
    sites=0;
    int n;
    auto read=[&](auto *p,size_t size){return std::fread(p,sizeof(*p),size,f)==size;};
    bool ok=read(&n,1)&&(n==64||n==96)&&read(&bonds,1)&&bonds==192&&read(coeff,4)
        &&read(left_,bonds)&&read(right_,bonds)&&read(coupling,bonds)
        &&read(pairing,n*n)&&read(response_mix,3)&&read(terms,bonds)&&std::fgetc(f)==EOF;
    std::fclose(f);
    if(!ok) return 2;
    int degree[96]={};
    for(int i=0;i<bonds;i++) {
        int a=left_[i],b=right_[i];
        if(a<0 || b>=n || a>=b || ++degree[a]>12 || ++degree[b]>12) return 3;
    }
    sites=n;
    return 0;
}
extern "C" void logpsi(const int8_t *x,int count,int n,double *re,double *im) {
    if(n==sites && n==64) batch<64>(x,count,re,im);
    else if(n==sites && n==96) batch<96>(x,count,re,im);
    else for(int i=0;i<count;i++) re[i]=im[i]=NAN;
}
