// Test the same evaluator on all zero-magnetization states of a 4x4 torus.
#include "mix.cpp"
extern "C" void tiny(int *bi, int *bj, double *J, double *f, double *tw,
                     int *x,int count,double *out) {
    Lat l{16,8,64,bi,bj,J,f};
    Weight weight{{tw[0],tw[1],tw[2],tw[3],tw[4],0.,tw[7]},.8,.64};
    Near nr{nullptr,nullptr};
    #pragma omp parallel for
    for(int row=0;row<count;row++) {
        State s(l),a(l);
        s.set(x+16*row);
        a.assign(s);
        vector<double> h(64);
        const Obs2 o=eval(s,nr,h);
        double st[7]={},U,basis;
        double V=moment(s,nr,h,weight.original,o,st,U),F=weight(U,V);
        int parity=0;
        for(int i:s.up) parity+=i;
        out[3*row]=F*std::exp(s.lg)*s.sg*(parity%2?-1.:1.);
        out[3*row+1]=local(s,a,nr,h,weight,o,F,V,&basis,st);
        out[3*row+2]=st[6];
    }
}
