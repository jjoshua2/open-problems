// SPDX-License-Identifier: Apache-2.0
// Coupled angular environments at relative lengths 1 and s.
// Reuse the tested radial edge values and derivatives, but contract
// products sparsely for the large unweighted feature metric.
#include "../flex24/angular.cpp"
namespace {
constexpr int nf2=2*(nf-1)+1;
using Local=std::array<Z,nf2>;
using Jac=std::array<Local,2>;
struct Bond {int i,j; Jac d;};

inline void merge(Local& u,int side,const Field& a) {
    for(int j=1;j<nf;j++)u[j+side*(nf-1)]=a[j];
}
inline Z get(const Local& u,int i){
    return i>=0?u[i]:std::conj(u[-i]);
}

template<bool grad, bool trace>
void compute(int rows,int n,int k,const int* terms,int models,const double* w,
        const double* x,const double* L,const double* inv,double a2,double s,
        const double* bg,double* out){
    int width=grad?2*n+2:1;
    #pragma omp parallel
    {
        std::vector<double> f(2*n);
        std::vector<Field> H[2],D[2];
        std::vector<Edge> E[2];
        std::vector<Bond> bonds;
        std::vector<std::vector<int>> nodes(n);
        std::vector<Local> adj(grad&&w?models:0);
        std::vector<Jac> J;
        std::vector<int> ids;
        std::vector<Z> gram(trace?4*nf2*nf2:0);
        for(int i=0;i<2;i++){
            H[i].resize(n);
            if(trace)D[i].resize(n);
            E[i].reserve(9*n);
        }
        #pragma omp for schedule(static)
        for(int l=0;l<rows;l++){
            double* y=out+size_t(l)*models*width;
            std::fill_n(y,models*width,0.);
            const double* u=x+size_t(l)*2*n;
            for(int h=0;h<2;h++){
                std::fill(H[h].begin(),H[h].end(),Field{});
                if(trace)std::fill(D[h].begin(),D[h].end(),Field{});
                E[h].clear();
                for(auto& a:H[h])for(int p=0;p<channels;p++)a[p+1]=-(h?s*s:1)*bg[p];
            }
            bonds.clear();
            for(int i=0;i<n;i++){
                nodes[i].clear();
                for(int r=0;r<2;r++) f[2*i+r]=u[2*i]*inv[r]+u[2*i+1]*inv[r+2];
            }
            for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
                double a=f[2*j]-f[2*i], b=f[2*j+1]-f[2*i+1];
                a-=std::nearbyint(a); b-=std::nearbyint(b);
                double dx=a*L[0]+b*L[2],dy=a*L[1]+b*L[3], r2=dx*dx+dy*dy;
                if(!(r2>0&&r2<4*a2))continue;
                if constexpr(grad){
                    nodes[i].push_back(bonds.size());nodes[j].push_back(bonds.size());
                    bonds.push_back(Bond{i,j,{}});
                }
                for(int h=0;h<2;h++){
                    double scale=h?a2*s*s:a2,t=r2/scale;
                    if(t>=4)continue;
                    add<grad,trace>(i,j,dx,dy,t,scale,H[h],D[h],E[h]);
                    if constexpr(grad){
                        merge(bonds.back().d[0],h,E[h].back().dx);
                        merge(bonds.back().d[1],h,E[h].back().dy);
                        E[h].pop_back();
                    }
                }
            }
            for(int i=0;i<n;i++){
                Local U{},V{};
                U[0]=1.;
                for(int h=0;h<2;h++){
                    merge(U,h,H[h][i]);
                    if(trace)merge(V,h,D[h][i]);
                }
                if constexpr(grad){
                    J.clear();ids.clear();
                    ids.push_back(i);
                    J.emplace_back();
                    for(int b:nodes[i]){
                        auto& e=bonds[b];
                        ids.push_back(e.i==i?e.j:e.i);
                        J.emplace_back();
                        for(int h=0;h<2;h++)for(int a=1;a<nf2;a++){
                            double sign=e.i==i?1.:-parity((a-1)%(nf-1)+1);
                            Z d=sign*e.d[h][a];
                            J.back()[h][a]=d;J[0][h][a]-=d;
                        }
                    }
                    if(w)std::fill(adj.begin(),adj.end(),Local{});
                }
                if constexpr(trace){
                    // The Gram matrix is bilinear. One block for a positive
                    // second slot, the other for its conjugate.
                    for(int a=1;a<nf2;a++)for(int b=1;b<=a;b++){
                        Z z{},v{};
                        for(auto& pair:J)for(auto& t:pair){
                            z+=t[a]*t[b];v+=t[a]*std::conj(t[b]);
                        }
                        gram[a*nf2+b]=gram[b*nf2+a]=z;
                        gram[(a+nf2)*nf2+b]=v;
                        gram[(b+nf2)*nf2+a]=std::conj(v);
                    }
                }
                auto G=[&](int a,int b){
                    int h=((a<0)!=(b<0))?nf2:0;
                    Z z=gram[(std::abs(a)+h)*nf2+std::abs(b)];
                    return a<0?std::conj(z):z;
                };
                for(int t=0;t<k;t++){
                    auto v=terms+t*4;
                    Z a=get(U,v[0]),b=get(U,v[1]),c=get(U,v[2]),d=get(U,v[3]);
                    Z ab=a*b,cd=c*d;
                    double value=(ab*cd).real();
                    if constexpr(!grad){
                        y[t]+=value;
                    }else{
                        Z part[]={b*cd,a*cd,ab*d,ab*c};
                        double tr=0.;
                        if constexpr(trace){
                            Z z=G(v[0],v[1])*cd+G(v[2],v[3])*ab+
                                (G(v[0],v[2])*b+G(v[1],v[2])*a)*d+
                                (G(v[0],v[3])*b+G(v[1],v[3])*a)*c;
                            tr=2*z.real();
                            for(int l=0;l<4;l++)tr+=(get(V,v[l])*part[l]).real();
                        }
                        for(int l=0;l<4;l++)if(v[l]>=0)part[l]=std::conj(part[l]);
                        if(w){
                            for(int h=0;h<models;h++){
                                double m=w[h*k+t];
                                if(m==0.)continue; // sparse single-range controls
                                y[h*width]+=m*value;
                                if(trace)y[h*width+1]+=m*tr;
                                for(int l=0;l<4;l++)adj[h][std::abs(v[l])]+=m*part[l];
                            }
                        }else{
                            double* result=y+t*width;
                            result[0]+=value;
                            if(trace)result[1]+=tr;
                            for(size_t j=0;j<J.size();j++)for(int h=0;h<2;h++){
                                double q=0.;
                                for(int l=0;l<4;l++)q+=dot(J[j][h][std::abs(v[l])],part[l]);
                                result[2+2*ids[j]+h]+=q;
                            }
                        }
                    }
                }
                if constexpr(grad)if(w){
                    for(int m=0;m<models;m++)for(size_t j=0;j<J.size();j++)for(int h=0;h<2;h++){
                        double q=0.;
                        for(int a=1;a<nf2;a++)q+=dot(J[j][h][a],adj[m][a]);
                        y[m*width+2+2*ids[j]+h]+=q;
                    }
                }
            }
        }
    }
}
}
extern "C" void two(int rows,int n,int terms,const int* factors,int models,const double* weights,
        const double* x,const double* L,const double* inv,double a2,double s,const double* bg,
        double* out,int order){
    auto fn=order==0?compute<false,false>:(order==1?compute<true,false>:compute<true,true>);
    fn(rows,n,terms,factors,models,weights,x,L,inv,a2,s,bg,out);
}
