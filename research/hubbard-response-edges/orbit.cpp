// Compile against the source of the shift-summed 6x16 entry. The Fast sampler
// and its local-energy routine operate on one copy. No on-disk weights change.
#include "16/fast_host.cpp"
extern "C" void values(const Par* m, const double* coef, double c0, int n,
                      const int8_t* x, double* out, int energies) {
    tables();
    scipy_openblas_set_num_threads64_(1);
    #pragma omp parallel
    {
        // A new stack object can reuse an old address and repeat its stamp.
        // Discard this worker's cached rows before creating the next object.
        scr.who=nullptr;
        Fast c;
        c.cc=coef;
        c.init(m,coef,c0);
        #pragma omp for schedule(dynamic,4)
        for (int k=0;k<n;k++) {
            memcpy(c.s.data(), x+(size_t)k*m->L,m->L);
            double* o=out+3*k;
            if (!c.refresh() || !sound(c)) {
                o[0]=o[1]=o[2]=NAN;
                continue;
            }
            o[0]=c.lpsi0+log(fabs(c.c0+c.cs));
            o[1]=csign(c);
            o[2]=energies ? c.eloc()/m->L : 0.;
        }
        scr.who=nullptr;
    }
}
// For directions only. Compute fresh amplitudes without constructing any hop tables.
extern "C" void amplitudes(const Par* m, const double* coef, double c0, int n,
                            const int8_t* x, double* out) {
    tables();
    scipy_openblas_set_num_threads64_(1);
    #pragma omp parallel
    {
        W1 w;
        w.init(m->L,m->N,m->KB);
        std::vector<int> at(m->N);
        #pragma omp for schedule(dynamic,8)
        for (int k=0;k<n;k++) {
            auto y=x+(size_t)k*m->L;
            place(y,m->L,at.data());
            int sign=0;
            double cs=0;
            double l=eval(*m,y,at.data(),w,sign,nullptr,coef,&cs);
            double* o=out+3*k;
            o[0]=l<=-1e299 ? NAN : l+log(fabs(c0+cs));
            o[1]=(c0+cs<0?-1:1)*sign;
            o[2]=0;
        }
    }
}
