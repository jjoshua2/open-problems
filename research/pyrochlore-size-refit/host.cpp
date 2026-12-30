// Stateless C ABI for the frozen diagonal + bond fit. Derived from the same
// amplitude as the training integrand. Never consult samples at evaluation time.
#include "action.cpp"
#include <cstdint>
#include <cstdio>
#include "fast.hpp"
namespace {
int n,nb;
vector<double> f,exch,weights;
vector<int> i1,i2,group;
Par2 param;
Lat lat;
template<class T>
bool get_array(FILE* f,vector<T>& v,size_t size) {
    v.resize(size);
    return std::fread(v.data(),sizeof(T),size,f)==size;
}
}
extern "C" int qmbl_init(const char* path) {
    FILE* src=std::fopen(path,"rb");
    if (!src) return 1;
    int h[2];
    double p[6];
    bool ok=std::fread(h,sizeof(int),2,src)==2 && (h[0]==96 || h[0]==108) && h[1]==3*h[0]
          && std::fread(p,sizeof(double),6,src)==6;
    if(!ok){std::fclose(src);return 2;}
    n=h[0]; nb=h[1];
    ok=get_array(src,f,n*n) && get_array(src,i1,nb) && get_array(src,i2,nb)
        && get_array(src,group,nb) && get_array(src,weights,width) && std::fgetc(src)==EOF;
    std::fclose(src);
    if(!ok || weights[0]!=0) return 3;
    for(int k=0;k<nb;k++) if(i1[k]<0 || i1[k]>=i2[k] || i2[k]>=n || group[k]<0 || group[k]>=12) return 4;
    param={p[0],p[1],p[2],p[3],p[4],0.,p[5]};
    exch.assign(nb,1.);
    lat={n,n/2,nb,i1.data(),i2.data(),exch.data(),f.data()};
    return 0;
}
extern "C" void logpsi(const int8_t* x,int count,int size,double* re,double* im) {
    if (size!=n || n==0){std::fill(re,re+count,NAN);std::fill(im,im+count,NAN);return;}
    #pragma omp parallel if(count>=32)
    {
        State s(lat);
        vector<double> scratch(nb);
        double stats[7]={};
        #pragma omp for schedule(static)
        for(int k=0;k<count;k++) {
            int spin[108],parity=0,num=0;
            for(int j=0;j<n;j++) {
                spin[j]=x[k*n+j];
                if(spin[j]==1){num++;parity+=j;}
            }
            if(num!=n/2){re[k]=im[k]=NAN;continue;}
            prepare(s,spin);
            Obs2 o=evaluate_all(s);
            double u,v=moment(s,{nullptr,nullptr},scratch,param,o,stats,u);
            auto a=basis_at(s,param,o,u,v,group.data());
            double factor=0;
            for(int j=1;j<width;j++)factor+=weights[j]*a[j];
            re[k]=s.lg+std::log(std::abs(factor));
            im[k]=((parity+(s.sg<0)+(factor<0))&1)?std::acos(-1.):0.;
        }
    }
}
