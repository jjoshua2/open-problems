// Real zero-momentum quadratic and cubic density products in two dimensions.
// q and g are physical and integer reciprocal vectors. terms has columns f,a,b,c.
// At fixed weights traverse all terms once and accumulate one set of derivatives.
#include <cmath>
#include <complex>
#include <algorithm>
#include <vector>
using namespace std;
using Z=complex<double>;

extern "C" void density(int rows,int n,int nq,const double* B,const int*g,const double*q,
                        int nf,int nt,const int*terms,const double*coeff,
                        const double*x,const double*w,double*out){
 #pragma omp parallel
 {
    vector<Z> z(n*nq),rho(nq),sens(nq);
    vector<int> used;
    vector<int> seen(nq);
    Z f[2][65][128];
    auto dot=[&](int i,int j){return q[2*i]*q[2*j]+q[2*i+1]*q[2*j+1];};
    #pragma omp for schedule(static)
    for(int row=0;row<rows;row++){
        auto X=x+row*n*2;
        for(int d=0;d<2;d++)for(int i=0;i<n;i++){
            Z a=polar(1.,X[2*i]*B[2*d]+X[2*i+1]*B[2*d+1]),v=1.;
            f[d][32][i]=1.;
            for(int l=1;l<=32;l++){
                v*=a;
                f[d][32+l][i]=v;
                f[d][32-l][i]=conj(v);
            }
        }
        for(int k=0;k<nq;k++){
            Z r=0;
            auto a=f[0][32+g[2*k]],b=f[1][32+g[2*k+1]];
            for(int i=0;i<n;i++){
                Z v=a[i]*b[i];z[k*n+i]=v;r+=v;
            }
            rho[k]=r;
        }
        int start=0;
        for(int j=0;j<(w?1:nf);j++){
            auto v=out+(row*(w?1:nf)+j)*(2+2*n);
            fill_n(v,2+2*n,0.);
            used.clear();
            auto add=[&](int a,Z u){
                if(!seen[a]){seen[a]=1;used.push_back(a);sens[a]=u;}
                else sens[a]+=u;
            };
            for(;start<nt;start++){
                auto p=terms+4*start;
                if(!w&&p[0]!=j)break;
                int a=p[1],b=p[2],c=p[3];
                double h=coeff[start]*(w?w[p[0]]:1.);
                Z d=c<0?Z(h):rho[c]*h;
                double r=real(rho[a]*rho[b]*d);
                v[0]+=r;
                add(a,rho[b]*d);add(b,rho[a]*d);
                v[1]-=(dot(a,a)+dot(b,b))*r;
                if(c<0)v[1]-=2*h*n*dot(a,b);
                else {
                    add(c,rho[a]*rho[b]*h);
                    v[1]-=dot(c,c)*r+2*h*(dot(a,b)*norm(rho[c])+dot(b,c)*norm(rho[a])+dot(c,a)*norm(rho[b]));
                }
            }
            for(int k:used){
                seen[k]=0;
                for(int i=0;i<n;i++){
                    double r=-imag(sens[k]*z[k*n+i]);
                    v[2+2*i]+=r*q[2*k];v[3+2*i]+=r*q[2*k+1];
                }
            }
        }
    }
 }
}
