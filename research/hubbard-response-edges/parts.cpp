// Inspect the thirteen partial contractions in the existing fp64 evaluator.
#include "16/fast_host.cpp"
extern "C" void parts(const Par *m, const double *coef, double c0, int rows,
                       const int8_t *x, double *out) {
    tables();
    scipy_openblas_set_num_threads64_(1);
    const int start[14]={0,7,14,21,28,38,44,54,64,70,86,102,118,128};
    const int stride=16;
    #pragma omp parallel
    {
        W1 w;
        w.init(m->L,m->N,m->KB);
        std::vector<int> at(m->N);
        std::vector<double> f(rk(m));
        #pragma omp for schedule(static)
        for(int j=0;j<rows;j++){
            const int8_t *s=x+(size_t)j*m->L;
            place(s,m->L,at.data());
            int sg=0;
            double *r=out+(size_t)stride*j;
            double log0=eval(*m,s,at.data(),w,sg,f.data(),nullptr,nullptr);
            std::fill(r,r+stride,0.);
            r[0]=log0; r[1]=sg; r[2]=c0;
            if(log0<=-1.e299)continue;
            for(int i=0;i<rk(m);i+=NTOT)
                for(int a=0;a<13;a++)
                    for(int k=start[a];k<start[a+1];k++)
                        r[3+a]+=coef[i+k]*f[i+k];
        }
    }
}
