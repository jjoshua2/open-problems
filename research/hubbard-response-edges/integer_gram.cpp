// Independent signed-integer check of the lower triangular Gram residual.
// |Q_ik| < 2^46, n <= 3200 and |A_ij * denominator| < 2^34.
// The dot products fit in 104 bits and absolute row sums in 117 bits.
#include <cstdint>
#include <vector>
#include <algorithm>
using wide = __int128;
using word = std::int64_t;
extern "C" int verify_gram(int n, const word* A, const word* Q, int scale, int denominator_bits,
                            word *bound) {
    if (n<1 || n>3200 || (scale!=19 && scale!=39) || denominator_bits<0 || denominator_bits>19) return 1;
    const wide factor=wide(1)<<(2*scale-denominator_bits);
    for (int i=0;i<n;++i) for (int j=0;j<n;++j) {
        word a=A[i*n+j],q=Q[i*n+j];
        if (a!=A[j*n+i] || a<=-(word(1)<<34) || a>=(word(1)<<34)) return 2;
        if ((j>i && q!=0) || q<=-(word(1)<<46) || q>=(word(1)<<46)) return 3;
    }
    std::vector<wide> margins(n);
    #pragma omp parallel
    {
        std::vector<wide> row(n,0);
        #pragma omp for schedule(dynamic,4)
        for (int i=0;i<n;++i) {
            auto u=Q+i*n;
            for (int j=0;j<=i;++j) {
                auto v=Q+j*n;
                wide sum=0;
                for (int k=0;k<=j;++k) sum+=wide(u[k])*v[k];
                wide r=wide(A[i*n+j])*factor-sum;
                if(i==j) row[i]+=r;
                else {
                    wide a=r<0?-r:r;
                    row[i]-=a;
                    row[j]-=a;
                }
            }
        }
        #pragma omp critical
        for(int i=0;i<n;++i) margins[i]+=row[i];
    }
    wide value=*std::min_element(margins.begin(),margins.end());
    if (value<=0 || value>=(wide(1)<<62)) return 4;
    *bound=word(value);
    return 0;
}
