// QMBL host adapter for the frozen signed spin polynomial. Stateless per row.
// The only persistent inputs are immutable checkpoint data after qmbl_init.
#include <cstdint>
#include <cstdio>
#include "../mix.cpp"
namespace {
int sites=0, bonds=0, left_[784],right_[784];
double coeff[4],coupling[784],pairing[196*196];

template<int n>
void make_blocks(State& s) {
    // In-place Gauss-Jordan inverse with partial pivoting. When rows are
    // permuted, undo the permutation on the inverse's columns using order.
    constexpr int N=2*n;
    const auto &f=s.L.f;
    // Pad to complete eight-lane loads. Only the first n columns contribute.
    constexpr int P=(n+7)/8*8;
    alignas(64) double D[n][P]{}, A[n][P]{}, B[n][P]{};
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
        for(int j=0;j<P;j++) D[k][j]*=b;
        for(int i=0;i<n;i++) if(i!=k) {
            double v=D[i][k];
            D[i][k]=0.;
            #pragma omp simd
            for(int j=0;j<P;j++) D[i][j]-=v*D[k][j];
        }
    }
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) B[i][order[j]]=D[i][j];
    // Six rows of Fdd B, then six rows each of Fdu - X Fuu and B Fuu.
    // Keep eight FP64 columns in registers. The final partial row block
    // duplicates the last input row in scratch space, storing each output once.
    using Vec=double __attribute__((vector_size(64)));
    auto load=[](const double *row) {
        Vec acc;
        __builtin_memcpy(&acc,row,sizeof(acc));
        return acc;
    };
    constexpr int R=6;
    alignas(64) double S[R][P]{},X[R][P]{},V[R][P]{},Y[R][P]{};
    for(int i=0;i<n;i+=R){
        int ids[R];
        for(int r=0;r<R;r++) {
            ids[r]=std::min(i+r,n-1);
            const double *row=f+s.dn[ids[r]]*N;
            for(int j=0;j<n;j++) {
                V[r][j]=row[s.up[j]];
                S[r][j]=row[s.dn[j]];
            }
        }
        for(int c=0;c<P;c+=8) {
            Vec v[R]{};
            for(int k=0;k<n;k++) {
                Vec t=load(&B[k][c]);
                #pragma GCC unroll 8
                for(int r=0;r<R;r++) v[r]+=S[r][k]*t;
            }
            for(int r=0;r<R;r++) __builtin_memcpy(X[r]+c,&v[r],64);
        }
        for(int c=0;c<P;c+=8) {
            Vec v[R]{},y[R]{};
            for(int r=0;r<R;r++) v[r]=load(&V[r][c]);
            for(int k=0;k<n;k++) {
                Vec t=load(&A[k][c]);
                #pragma GCC unroll 8
                for(int r=0;r<R;r++) {
                    v[r]-=X[r][k]*t;
                    y[r]+=B[ids[r]][k]*t;
                }
            }
            for(int r=0;r<R;r++) {
                __builtin_memcpy(V[r]+c,&v[r],64);
                __builtin_memcpy(Y[r]+c,&y[r],64);
            }
        }
        for(int r=0;r<R && i+r<n;r++) {
            double *m=s.M.data()+2*(i+r)*N;
            for(int j=0;j<n;j++) {
                m[2*j]=X[r][j]; m[2*j+1]=V[r][j];
                m[N+2*j]=-B[i+r][j]; m[N+2*j+1]=Y[r][j];
            }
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
            double F=1-p.t*U+p.s*V;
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
    bool ok=read(&n,1)&&n==196&&read(&bonds,1)&&bonds==784&&read(coeff,4)
        &&read(left_,bonds)&&read(right_,bonds)&&read(coupling,bonds)
        &&read(pairing,n*n)&&std::fgetc(f)==EOF;
    std::fclose(f);
    if(!ok) return 2;
    int degree[196]={};
    for(int i=0;i<bonds;i++) {
        int a=left_[i],b=right_[i];
        if(a<0 || b>=n || a>=b || ++degree[a]>12 || ++degree[b]>12) return 3;
    }
    sites=n;
    return 0;
}
extern "C" void logpsi(const int8_t *x,int count,int n,double *re,double *im) {
    if(n==sites && n==196) batch<196>(x,count,re,im);
    else for(int i=0;i<count;i++) re[i]=im[i]=NAN;
}
