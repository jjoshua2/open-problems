// Same rebuild as the patched orbit.cpp. Return the bare ratio alongside the energy.
#include "16/fast_host.cpp"
extern "C" void bridge_values(const Par* m, const double* coef, double c0, int n,
                              const int8_t* x, double* out) {
    tables();
    scipy_openblas_set_num_threads64_(1);
    #pragma omp parallel
    {
        scr.who=nullptr;
        Fast c;
        c.cc=coef;
        c.init(m,coef,c0);
        #pragma omp for schedule(dynamic,4)
        for (int k=0;k<n;k++) {
            memcpy(c.s.data(), x+(size_t)k*m->L,m->L);
            double* o=out+4*k;
            if (!c.refresh() || !sound(c) || c.c0+c.cs==0) {
                o[0]=o[1]=o[2]=o[3]=NAN;
                continue;
            }
            o[0]=c.lpsi0+log(fabs(c.c0+c.cs));
            o[1]=csign(c);
            o[3]=1./(c.c0+c.cs);
            o[2]=c.eloc()/m->L;
        }
        scr.who=nullptr;
    }
}
