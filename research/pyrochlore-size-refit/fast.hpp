// Adapted from jjoshua2/verifier 248067cf qrec_verify/guide.cpp. Pad scratch only.
template<int n>
void make_blocks(State& s) {
    // In-place Gauss-Jordan inverse with partial pivoting. When rows are
    // permuted, undo the permutation on the inverse's columns using order.
    constexpr int N=2*n;
    const auto &f=s.L.f;
    constexpr int P = (n+7)/8*8;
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
            for(int j=0;j<P;j++) std::swap(D[k][j],D[p][j]);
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
    {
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
                constexpr int pitch=N;
                double *m=s.M.data()+2*(i+r)*pitch;
                for(int j=0;j<n;j++) {
                    m[2*j]=X[r][j]; m[2*j+1]=V[r][j];
                    m[pitch+2*j]=-B[i+r][j]; m[pitch+2*j+1]=Y[r][j];
                }
            }
        }
    }
}
static void prepare(State& s, int* spin) {
    int a=0,b=0;
    for(int i=0;i<s.N;i++){
        s.spin[i]=spin[i];
        if(spin[i]>0){s.up[a]=i; s.slot[i]=a++;}
        else {s.dn[b]=i; s.slot[i]=b++;}
    }
    if(s.N==96)make_blocks<48>(s);
    else make_blocks<54>(s);
}
