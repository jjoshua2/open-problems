// SPDX-License-Identifier: Apache-2.0
// Reuse the edge traversal and radial identities, including the contact rules.
#include "angular.cpp"

namespace {
using Both=std::array<Z,2*nf>;
void extend(const Field& a, Both& b) {
    for(int i=0;i<nf;i++){ b[i]=a[i]; b[i+nf]=std::conj(a[i]); }
}

// Plain products on factors that already encode their own conjugation.
using Traces=std::array<Both,2*nf>;
void grams(const std::vector<std::array<Field,2>>& jac, Traces& out) {
    for(int i=0;i<nf;i++)for(int j=0;j<=i;j++){
        Z a{},b{};
        for(const auto& vec:jac){
            for(const Field& w:vec){
                a+=w[i]*w[j];
                b+=w[i]*std::conj(w[j]);
            }
        }
        out[i][j]=out[j][i]=a;
        out[i+nf][j+nf]=out[j+nf][i+nf]=std::conj(a);
        out[i][j+nf]=out[j+nf][i]=b;
        out[j][i+nf]=out[i+nf][j]=std::conj(b);
    }
}

template<bool deriv,bool second>
void fourth(int count,int n,int terms,const int* factors,int models,
            const double* weights,const double* x,const double* L,const double* inv,
            double a2,const double* background,double* result) {
    const int width=deriv ? 2*n+2 : 1;
    #pragma omp parallel
    {
        std::vector<double> frac(2*n);
        std::vector<Edge> edges;
        edges.reserve(n*10);
        std::vector<Field> H(n), adj(deriv?n*models:0), lap(second?n:0);
        std::vector<std::vector<std::array<Field,2>>> J(second?n:0);
        Traces G;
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
                Both A,D;
                extend(H[b],A);
                if constexpr(second){
                    extend(lap[b],D);
                    grams(J[b],G);
                }
                for(int l=0;l<terms;l++){
                    const int *ix=factors+4*l;
                    int i=ix[0],j=ix[1],k=ix[2],r=ix[3];
                    Z P=A[i]*A[j],Q=A[k]*A[r];
                    double value=(P*Q).real();
                    if constexpr(!deriv){
                        out[l]+=value;
                    } else {
                        Z di=A[j]*Q,dj=A[i]*Q,dk=P*A[r],dr=P*A[k];
                        double tr=0.;
                        if constexpr(second){
                            tr=(D[i]*di+D[j]*dj+D[k]*dk+D[r]*dr+
                                2.*(G[i][j]*Q+G[k][r]*P+
                                    (G[i][k]*A[j]+G[j][k]*A[i])*A[r]+
                                    (G[i][r]*A[j]+G[j][r]*A[i])*A[k])).real();
                        }
                        if(i<nf) di=std::conj(di);
                        if(j<nf) dj=std::conj(dj);
                        if(k<nf) dk=std::conj(dk);
                        if(r<nf) dr=std::conj(dr);
                        auto accumulate=[&](int m,double w){
                            auto& v=adj[b*models+m];
                            v[i%nf]+=w*di;v[j%nf]+=w*dj;v[k%nf]+=w*dk;v[r%nf]+=w*dr;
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

extern "C" void wide(int rows,int n,int terms,const int* factors,int models,
        const double* weights,const double* x,const double* L,const double* inv,
        double a2,const double* background,double* result,int order){
    auto fn=order==0 ? fourth<false,false> : (order==1 ? fourth<true,false> : fourth<true,true>);
    fn(rows,n,terms,factors,models,weights,x,L,inv,a2,background,result);
}
