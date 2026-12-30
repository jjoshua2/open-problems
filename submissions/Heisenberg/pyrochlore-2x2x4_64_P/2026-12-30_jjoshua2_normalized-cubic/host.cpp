#define PACKED
// Stateless evaluator for a frozen screen fit, with the same coefficients and
// arithmetic as spin.cpp. Folds the five calibrated constants and coefficients
// into the binary checkpoint. 'init' reads the original state prefix.
#include "spin.cpp"
namespace {
Config fixed;
Row weights;
int selected;
}
extern "C" int qmbl_init(const char* path) {
    int status=init(path);
    if(status)return status;
    FILE* f=std::fopen(path,"rb");
    if(!f)return 4;
    double p[5];
    bool ok=!std::fseek(f,-long(sizeof(int)+sizeof(p)+P*sizeof(double)),SEEK_END)
        &&std::fread(&selected,sizeof(int),1,f)==1
        &&std::fread(p,sizeof(double),5,f)==5
        &&std::fread(weights.data(),sizeof(double),P,f)==P;
    std::fclose(f);
    if(!ok||selected<1||selected>3||p[1]<=0||p[4]<=0)return 5;
    fixed={p[0],p[1],p[2],p[3],p[4]};
    return 0;
}
extern "C" void logpsi(const int8_t* x,int count,int size,double* re,double* im) {
    if(size!=N)return;
    #pragma omp parallel if(count>=16)
    {
        State s(lattice);
        Aux tmp;
        #pragma omp for schedule(static)
        for(int k=0;k<count;k++){
            int spin[96],nup=0,parity=0;
            for(int i=0;i<N;i++){
                spin[i]=x[k*N+i];
                if(spin[i]==1){nup++; parity+=i;}
            }
            if(nup!=N/2) {re[k]=im[k]=NAN; continue;}
            s.set(spin);
            double work[192]={};
            double *transport=nullptr;
#ifdef TRANSPORT
            if(selected!=3)transport=work;
            Obs2 o=evaluate_all(s,transport);
#else
            Obs2 o=evaluate_all(s);
#endif
            Val v=eval2(s,o,tmp);
            Row a{};
            a[0]=1; a[1]=v.u; a[2]=v.v; a[3]=previous(s,v.u,v.v);
            if(selected==3) {
                Row b{};
                action(s,o,v,tmp,b,false);
                a[26]=b[2];
            } else {
                cubic(s,o,v,tmp,fixed,a,selected==2,transport);
            }
            double z=0;
            for(int j=0;j<P;j++)z+=weights[j]*a[j];
            re[k]=s.lg+std::log(std::abs(z));
            im[k]=((parity+(s.sg<0)+(z<0))&1)?std::acos(-1.):0.;
        }
    }
}
