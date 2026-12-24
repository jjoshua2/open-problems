// log|det| by blocked LU, matrix stored by rows (ld multiple of 16, 64-byte aligned), pivoting over rows. Whole-row swaps and the triangular solve then run on contiguous memory.
template<class T> struct VT; template<> struct VT<float>{typedef __m512 v;typedef __mmask16 k;static const int w=16;static inline v l(const float*p){return _mm512_loadu_ps(p);}static inline v lm(k m,const float*p){return _mm512_maskz_loadu_ps(m,p);}static inline void s(float*p,v a){_mm512_storeu_ps(p,a);}static inline v b(float a){return _mm512_set1_ps(a);}static inline v fn(v a,v b_,v c){return _mm512_fnmadd_ps(a,b_,c);}static inline v abs(v a){return _mm512_abs_ps(a);}static inline v mx(v a,v b_){return _mm512_max_ps(a,b_);}static inline float rm(v a){return _mm512_reduce_max_ps(a);}static inline k eq(v a,v b_){return _mm512_cmp_ps_mask(a,b_,_CMP_EQ_OQ);}};
template<> struct VT<double>{typedef __m512d v;typedef __mmask8 k;static const int w=8;static inline v l(const double*p){return _mm512_loadu_pd(p);}static inline v lm(k m,const double*p){return _mm512_maskz_loadu_pd(m,p);}static inline void s(double*p,v a){_mm512_storeu_pd(p,a);}static inline v b(double a){return _mm512_set1_pd(a);}static inline v fn(v a,v b_,v c){return _mm512_fnmadd_pd(a,b_,c);}static inline v abs(v a){return _mm512_abs_pd(a);}static inline v mx(v a,v b_){return _mm512_max_pd(a,b_);}static inline double rm(v a){return _mm512_reduce_max_pd(a);}static inline k eq(v a,v b_){return _mm512_cmp_pd_mask(a,b_,_CMP_EQ_OQ);}};
template<class T,int NBK> static double lur(T*A,int n,int ld){typedef VT<T> O;typedef typename O::v v;const int w=O::w;double lg=0,pr=1;alignas(64) static thread_local T W[NBK*640];
  for(int k=0;k<n;k+=NBK){const int b=std::min(NBK,n-k),m=n-k,mp=(m+w-1)/w*w;int pv[NBK];
    // panel copied to columns, padded with zeros
    for(int i=0;i<m;i++){const T*r=A+(size_t)ld*(k+i)+k;for(int j=0;j<b;j++)W[(size_t)mp*j+i]=r[j];}for(int j=0;j<b;j++)for(int i=m;i<mp;i++)W[(size_t)mp*j+i]=0;
    for(int j=0;j<b;j++){T*c=W+(size_t)mp*j;const int s0=j/w*w;typename O::k m0=(typename O::k)(~0u<<(j-s0));v q=O::abs(O::lm(m0,c+s0));for(int i=s0+w;i<mp;i+=w)q=O::mx(q,O::abs(O::l(c+i)));T mx=O::rm(q);int p=j;if(std::fabs(c[j])!=mx){v t=O::b(mx);unsigned h=(unsigned)(O::eq(O::abs(O::lm(m0,c+s0)),t)&m0);int i=s0;while(!h){i+=w;h=(unsigned)O::eq(O::abs(O::l(c+i)),t);}p=i+__builtin_ctz(h);}
      pv[j]=p;if(p!=j)for(int z=0;z<b;z++)std::swap(W[(size_t)mp*z+j],W[(size_t)mp*z+p]);pr*=mx;if((j&7)==7||j==b-1){lg+=std::log(pr);pr=1;}
      const T iv=1/c[j];const int s1=(j+1)/w*w;const typename O::k m1=(typename O::k)(~0u<<(j+1-s1));{const v I_=O::b(iv);
        if constexpr(w==16){_mm512_mask_storeu_ps(c+s1,m1,_mm512_mul_ps(_mm512_loadu_ps(c+s1),I_));for(int i=s1+w;i<mp;i+=w)O::s(c+i,_mm512_mul_ps(O::l(c+i),I_));}else{_mm512_mask_storeu_pd(c+s1,m1,_mm512_mul_pd(_mm512_loadu_pd(c+s1),I_));for(int i=s1+w;i<mp;i+=w)O::s(c+i,_mm512_mul_pd(O::l(c+i),I_));}}
      int z=j+1;for(;z<b;z+=4){const int e=std::min(4,b-z);v f[4];for(int y=0;y<e;y++)f[y]=O::b(W[(size_t)mp*(z+y)+j]);
        {v l0=O::lm(m1,c+s1);for(int y=0;y<e;y++){T*d=W+(size_t)mp*(z+y)+s1;O::s(d,O::fn(l0,f[y],O::l(d)));}}
        for(int i=s1+w;i<mp;i+=w){v l0=O::l(c+i);for(int y=0;y<e;y++){T*d=W+(size_t)mp*(z+y)+i;O::s(d,O::fn(l0,f[y],O::l(d)));}}}}
    const int k2=k+b;if(k2>=n)break;
    // rows: swaps, solve and update, column strips of 2 vectors
    const int c0=k2/w*w;for(int j=0;j<b;j++)if(pv[j]!=j){T*x=A+(size_t)ld*(k+j),*y=A+(size_t)ld*(k+pv[j]);for(int i=c0;i<n;i+=w){v a=O::l(x+i),c=O::l(y+i);O::s(x+i,c);O::s(y+i,a);}}
    alignas(64) T Lr[6*NBK];
    for(int q=c0;q<n;q+=2*w){v u[NBK][2];for(int a=0;a<b;a++){T*r=A+(size_t)ld*(k+a)+q;v x=O::l(r),y=O::l(r+w);for(int e=0;e<a;e++){v t=O::b(W[(size_t)mp*e+a]);x=O::fn(t,u[e][0],x);y=O::fn(t,u[e][1],y);}u[a][0]=x;u[a][1]=y;}
      for(int i=k2;i<n;i+=6){const int h=std::min(6,n-i);T*r=A+(size_t)ld*i+q;const T*l=W+(i-k);
        if(h==6){v x[6],y[6];
          #pragma GCC unroll 6
          for(int z=0;z<6;z++){x[z]=O::l(r+(size_t)ld*z);y[z]=O::l(r+(size_t)ld*z+w);}
          #pragma GCC unroll 16
          for(int a=0;a<b;a++){const v p0=u[a][0],p1=u[a][1];const T*la=l+(size_t)mp*a;
            #pragma GCC unroll 6
            for(int z=0;z<6;z++){v t=O::b(la[z]);x[z]=O::fn(t,p0,x[z]);y[z]=O::fn(t,p1,y[z]);}}
          #pragma GCC unroll 6
          for(int z=0;z<6;z++){O::s(r+(size_t)ld*z,x[z]);O::s(r+(size_t)ld*z+w,y[z]);}}
        else for(int z=0;z<h;z++){v x=O::l(r+(size_t)ld*z),y=O::l(r+(size_t)ld*z+w);for(int a=0;a<b;a++){v t=O::b(l[(size_t)mp*a+z]);x=O::fn(t,u[a][0],x);y=O::fn(t,u[a][1],y);}O::s(r+(size_t)ld*z,x);O::s(r+(size_t)ld*z+w,y);}}}}
  return lg;}
