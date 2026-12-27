// SPDX-License-Identifier: Apache-2.0
// Scalar, rotation invariant, finite range. The cutoff lies strictly inside
// the centered fundamental parallelogram (checked by the Python caller).
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <vector>

namespace {
using Z=std::complex<double>;
constexpr int degree=6, channels=3, nf=(degree+1)*channels+1;
using Field=std::array<Z,nf>;
struct Edge { int i,j; Field dx,dy; };
inline double dot(Z a,Z b){return a.real()*b.real()+a.imag()*b.imag();}
inline int parity(int k){return ((k-1)/channels)%2 ? -1 : 1;}

// Add both orientations of one edge. dx,dy are derivatives with respect to j.
template<bool deriv,bool second>
inline void add(int i,int j,double x,double y,double u,double a2,
                std::vector<Field>& H,std::vector<Field>& lap,
                std::vector<Edge>& edges) {
    const double r2=x*x+y*y, r=std::sqrt(r2), z=u-1, v=4-u;
    const double q=std::exp(-z)/27., f=u*u*v*v*v;
    const double df=2*u*v*v*v-3*u*u*v*v;
    const double ddf=2*v*v*v-12*u*v*v+6*u*u*v;
    const double w[3]={q*f,q*f*z,q*f*z*z};
    const double s=q*(df-f), g[3]={s,w[0]+s*z,2*w[1]+s*z*z};
    const double t=q*(ddf-2*df+f), h[3]={t,2*s+t*z,2*w[0]+4*s*z+t*z*z};
    const Z base(x/r,y/r);
    Z phase(1.);
    Edge* e=nullptr;
    if constexpr(deriv){
        edges.emplace_back();
        e=&edges.back();
        e->i=i;e->j=j;
    }
    for(int m=0;m<=degree;m++,phase*=base) {
        const double sign=m%2 ? -1. : 1.;
        for(int p=0;p<channels;p++){
            int k=1+channels*m+p;
            Z val=w[p]*phase;
            H[i][k]+=val;
            H[j][k]+=sign*val;
            if constexpr(deriv){
                const double d=2*g[p]/a2, b=m*w[p]/r2;
                e->dx[k]=Z(x*d,-y*b)*phase;
                e->dy[k]=Z(y*d, x*b)*phase;
            }
            if constexpr(second){
                // Both endpoints contribute to the full Laplacian.
                Z l=(8*(u*h[p]+g[p])/a2-2*m*m*w[p]/r2)*phase;
                lap[i][k]+=l;
                lap[j][k]+=sign*l;
            }
        }
    }
}

// Second derivatives of a cubic with respect to the fields, contracted
// against two copies of ONE coordinate derivative of those fields.
inline double cross(const Field& a,const Field& d,int i,int j,int k) {
    return 2*(dot(d[i]*d[j],a[k])+dot(d[i]*a[j]+a[i]*d[j],d[k]));
}

template<bool deriv,bool second>
void batch(int count,int n,int terms,const int* factors,int models,
           const double* weights,const double* x,const double* L,
           const double* inv,double a2,const double* background,double* result) {
    const int width=deriv ? 2*n+2 : 1;
    #pragma omp parallel
    {
        std::vector<double> frac(2*n);
        std::vector<Edge> edges;
        edges.reserve(n*10);
        std::vector<Field> H(n), adj(deriv?n*models:0), lap(second?n:0);
        std::vector<std::vector<std::array<Field,2>>> J(second?n:0);
        #pragma omp for schedule(static)
        for(int row=0;row<count;row++) {
            const double* X=x+size_t(row)*2*n;
            double* out=result+size_t(row)*width*models;
            std::fill_n(out,width*models,0.);
            std::fill(H.begin(),H.end(),Field{});
            std::fill(adj.begin(),adj.end(),Field{});
            std::fill(lap.begin(),lap.end(),Field{});
            edges.clear();
            for(int i=0;i<n;i++){
                H[i][0]=1.;
                for(int p=0;p<channels;p++) H[i][p+1]=-background[p];
                for(int p=0;p<2;p++)frac[2*i+p]=X[2*i]*inv[p]+X[2*i+1]*inv[p+2];
            }
            for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
                double a=frac[2*j]-frac[2*i], b=frac[2*j+1]-frac[2*i+1];
                a-=std::nearbyint(a);
                b-=std::nearbyint(b);
                double dx=a*L[0]+b*L[2],dy=a*L[1]+b*L[3];
                double u=(dx*dx+dy*dy)/a2;
                if(u>0 && u<4)add<deriv,second>(i,j,dx,dy,u,a2,H,lap,edges);
            }
            if constexpr(second){
                for(auto& v:J){v.clear();v.emplace_back();}
                for(const Edge& e:edges){
                    for(int p : {e.i,e.j}){
                        auto& v=J[p];
                        v.emplace_back();
                        for(int k=1;k<nf;k++){
                            double sign=(p==e.i?1.:-parity(k));
                            v.back()[0][k]=sign*e.dx[k];
                            v.back()[1][k]=sign*e.dy[k];
                            v[0][0][k]-=v.back()[0][k];
                            v[0][1][k]-=v.back()[1][k];
                        }
                    }
                }
            }
            for(int b=0;b<n;b++){
                const Field& A=H[b];
                for(int l=0;l<terms;l++){
                    int i=factors[3*l],j=factors[3*l+1],k=factors[3*l+2];
                    Z dK=A[i]*A[j];
                    double value=dot(dK,A[k]);
                    if constexpr(!deriv){
                        out[l]+=value;
                    } else {
                        Z dI=std::conj(A[j])*A[k], dJ=std::conj(A[i])*A[k];
                        double tr=0.;
                        if constexpr(second){
                            tr=dot(lap[b][i],dI)+dot(lap[b][j],dJ)+dot(lap[b][k],dK);
                            for(const auto& D:J[b])
                                tr+=cross(A,D[0],i,j,k)+cross(A,D[1],i,j,k);
                        }
                        auto accumulate=[&](int m,double w){
                            auto& v=adj[b*models+m];
                            v[i]+=w*dI;v[j]+=w*dJ;v[k]+=w*dK;
                            out[m*width]+=w*value;
                            if constexpr(second)out[m*width+1]+=w*tr;
                        };
                        if(!weights)accumulate(l,1.);
                        else for(int m=0;m<models;m++)accumulate(m,weights[m*terms+l]);
                    }
                }
            }
            if constexpr(deriv){
                for(const Edge& e:edges)for(int m=0;m<models;m++){
                    double gx=0.,gy=0.;
                    const Field& a=adj[e.i*models+m];
                    const Field& b=adj[e.j*models+m];
                    for(int k=1;k<nf;k++){
                        Z w=a[k]+double(parity(k))*b[k];
                        gx+=dot(w,e.dx[k]);
                        gy+=dot(w,e.dy[k]);
                    }
                    auto v=out+m*width+2;
                    v[2*e.i]-=gx; v[2*e.i+1]-=gy;
                    v[2*e.j]+=gx; v[2*e.j+1]+=gy;
                }
            }
        }
    }
}
}

extern "C" void angular(int rows,int n,int terms,const int* factors,int models,
        const double* weights,const double* x,const double* L,const double* inv,
        double a2,const double* background,double* result,int order){
    auto fn=order==0 ? batch<false,false> : (order==1 ? batch<true,false> : batch<true,true>);
    fn(rows,n,terms,factors,models,weights,x,L,inv,a2,background,result);
}
