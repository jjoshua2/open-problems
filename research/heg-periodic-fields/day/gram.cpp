// Sum per-configuration kinetic metrics. BLAS must be single-threaded.
#include <cblas.h>
#include <omp.h>
#include <algorithm>
#include <vector>

extern "C" void gram(int samples, int cols, int width, int update, const double *x, double *out){
    int threads = std::min(samples,omp_get_max_threads());
    int full = cols-update;
    std::vector<double> tmp((size_t)threads*cols*update);
    #pragma omp parallel num_threads(threads)
    {
        auto dest=tmp.data()+(size_t)omp_get_thread_num()*cols*update;
        #pragma omp for schedule(static)
        for(int i=0;i<samples;i++){
            auto A=x+(size_t)i*width*cols;
            if(full==0)
                cblas_dsyrk(CblasRowMajor,CblasLower,CblasNoTrans,cols,width,1.,A,width,1.,dest,cols);
            else
                cblas_dgemm(CblasRowMajor,CblasNoTrans,CblasTrans,update,cols,width,
                            1.,A+full*width,width,A,width,1.,dest,cols);
        }
    }
    #pragma omp parallel for schedule(static)
    for(int i=full;i<cols;i++)for(int j=0;j<=i;j++){
        double total=0;
        for(int k=0;k<threads;k++)total+=tmp[((size_t)k*update+i-full)*cols+j];
        out[i*cols+j]=out[j*cols+i]=total;
    }
}
