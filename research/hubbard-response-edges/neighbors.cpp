// All legal hops in original-coordinate order. See Fast::eloc for fermion signs.
// Each column gives the bare and corrected values for one translated component,
// divided by its signed corrected value at the parent. Permutation parity and
// the hopping sign cancel when this ratio is multiplied by -1 in the sum.
#include "16/fast_host.cpp"
extern "C" void neighbor_values(const Par* m, const double* coef, double c0, int n,
                               const int8_t* x, int sh, int full, double* out){
    tables();scipy_openblas_set_num_threads64_(1);
    const int L=m->L, ly=L/6;
    #pragma omp parallel
    {
        scr.who=nullptr;
        Fast c;c.cc=coef;c.init(m,coef,c0);
        #pragma omp for schedule(dynamic,4)
        for (int k=0;k<n;k++){
            auto move=[&](int i){return i/ly*ly+(i%ly+sh)%ly;};
            auto row=x+(size_t)k*L;
            for(int i=0;i<L;i++)c.s[move(i)]=row[i];
            double* o=out+(size_t)k*2*(8*L+1);
            o[0]=o[1]=NAN;
            if(!c.refresh() || !sound(c) || c.c0+c.cs==0)continue;
            c.flush();
            const double ref=c.c0+c.cs;
            o[0]=1/ref;o[1]=c.lpsi0+log(fabs(ref));
            int j=1;
            for(int t=0;t<2;t++)for(int i=0;i<L;i++)if((row[i]>>t)&1)for(int d=0;d<4;d++){
                int e=m->nn[4*i+d];if((row[e]>>t)&1)continue;
                double a=c.propose(move(i),move(e),row[i]^(1<<t),row[e]^(1<<t),false);
                o[2*j]=a/ref;
                if(a==0)o[2*j]=NAN; // stop and check a singular bare determinant
                else if(full)o[2*j+1]=a*c.factor()/ref;
                ++j;
            }
        }
        scr.who=nullptr;
    }
}
