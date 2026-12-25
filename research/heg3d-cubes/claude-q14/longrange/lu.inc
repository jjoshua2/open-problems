// log|det| by blocked LU with partial pivoting, tuned for 50 to 130 rows; A is column-major m x m and is overwritten
static double logdet(double*A,int m){const int B=8;double lg=0;
  for(int k=0;k<m;k+=B){int kb=std::min(B,m-k),e=k+kb;int pv[8];
    for(int j=k;j<e;j++){double*c=A+(size_t)m*j;int p=j;double b=std::fabs(c[j]);for(int i=j+1;i<m;i++){double z=std::fabs(c[i]);if(z>b){b=z;p=i;}}pv[j-k]=p;lg+=std::log(b);
      if(p!=j)for(int l=k;l<e;l++)std::swap(A[j+(size_t)m*l],A[p+(size_t)m*l]);double iv=1/c[j];
      #pragma omp simd
      for(int i=j+1;i<m;i++)c[i]*=iv;
      for(int l=j+1;l<e;l++){double*d=A+(size_t)m*l,f=d[j];
        #pragma omp simd
        for(int i=j+1;i<m;i++)d[i]-=f*c[i];}}
    if(e>=m)break;
    const double*L[8];for(int p=0;p<8;p++)L[p]=A+(size_t)m*(k+(p<kb?p:0));
    auto prep=[&](double*d){for(int j=0;j<kb;j++)if(pv[j]!=k+j)std::swap(d[k+j],d[pv[j]]);for(int j=0;j<kb;j++){double f=d[k+j];for(int i=j+1;i<kb;i++)d[k+i]-=f*L[j][k+i];}};
    int l=e;for(;l+4<=m;l+=4){double*d0=A+(size_t)m*l,*d1=d0+m,*d2=d1+m,*d3=d2+m;prep(d0);prep(d1);prep(d2);prep(d3);const double*u0=d0+k,*u1=d1+k,*u2=d2+k,*u3=d3+k;
      int i=e;for(;i<m;i+=8){__mmask8 mk=i+8<=m?0xff:(__mmask8)((1u<<(m-i))-1);__m512d a0=_mm512_maskz_loadu_pd(mk,d0+i),a1=_mm512_maskz_loadu_pd(mk,d1+i),a2=_mm512_maskz_loadu_pd(mk,d2+i),a3=_mm512_maskz_loadu_pd(mk,d3+i);
        for(int p=0;p<8;p++){__m512d v=_mm512_maskz_loadu_pd(mk,L[p]+i);a0=_mm512_fnmadd_pd(v,_mm512_set1_pd(u0[p]),a0);a1=_mm512_fnmadd_pd(v,_mm512_set1_pd(u1[p]),a1);a2=_mm512_fnmadd_pd(v,_mm512_set1_pd(u2[p]),a2);a3=_mm512_fnmadd_pd(v,_mm512_set1_pd(u3[p]),a3);}
        _mm512_mask_storeu_pd(d0+i,mk,a0);_mm512_mask_storeu_pd(d1+i,mk,a1);_mm512_mask_storeu_pd(d2+i,mk,a2);_mm512_mask_storeu_pd(d3+i,mk,a3);}}
    for(;l<m;l++){double*d=A+(size_t)m*l;prep(d);for(int p=0;p<kb;p++){double f=d[k+p];const double*v=L[p];
        #pragma omp simd
        for(int i=e;i<m;i++)d[i]-=f*v[i];}}}
  return lg;}
