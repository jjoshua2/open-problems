// Insert inside Trial. M0=[A, diag(+/- .5) B], C=M0^-1 B.
// Average the inverse contractions BEFORE differentiating the rows.
bool invert(double *a,int n0,double &logabs,double &sgn){
    int ip[n],info,sz=64*n;
    double work[64*n];
    dgetrf_(&n0,&n0,a,&n0,ip,&info);
    if(info)return false;
    double high=0,low=INFINITY;
    for(int j=0;j<n0;j++){
        double u=a[j*n0+j];
        if((ip[j]!=j+1)!=(u<0))sgn=-sgn;
        low=min(low,abs(u));high=max(high,abs(u));logabs+=log(abs(u));
    }
    if(low<1e-9*high)return false;
    dgetri_(&n0,a,&n0,ip,work,&sz,&info);
    return !info && isfinite(logabs);
}

bool reduced(double*g,double &sign,double&v,double&cancel){
    double log0=0,s0=1;
    for(int i=0;i<n;i++){
        copy_n(orb[i],m,mat[i]);
        for(int j=m;j<n;j++)mat[i][j]=(i<m?-.5:.5)*orb[i][j];
    }
    if(!invert(*mat,n,log0,s0))return false;
    double C[n][m];
    cblas_dgemm(CblasRowMajor,CblasNoTrans,CblasNoTrans,n,m,n,1.,*mat,n,orb[0]+m,n,0.,*C,m);
    double H[m][m]={},U[m][m]={},total=0,absolute=0,peak=-INFINITY;
    double T[m][m];
    for(int l=0;l<order;l++){
        double d=grid[2*l]-.5,a=log(grid[2*l+1]),sg=1;
        for(int i=0;i<m;i++)for(int j=0;j<m;j++)
            T[i][j]=(i==j)-d*C[m+i][j];
        if(!invert(*T,m,a,sg))return false;
        double change=a>peak?exp(peak-a):1.;
        peak=max(a,peak);
        double w=sg*exp(a-peak);
        total=change*total+w;absolute=change*absolute+abs(w);
        for(int i=0;i<m;i++)for(int j=0;j<m;j++){
            H[i][j]=H[i][j]*change+w*T[i][j];
            U[i][j]=U[i][j]*change+(d*w)*T[i][j];
        }
    }
    if(!(abs(total)>1e-6*absolute))return false;
    // Only columns i of the angular-averaged inverse for row i are needed.
    double P[m][n],Q[m][n];
    cblas_dgemm(CblasRowMajor,CblasNoTrans,CblasNoTrans,m,n,m,1./total,*U,m,mat[m],n,0.,*P,n);
    cblas_dgemm(CblasRowMajor,CblasNoTrans,CblasNoTrans,m,n,m,1./total,*H,m,mat[m],n,0.,*Q,n);
    cblas_dgemm(CblasRowMajor,CblasNoTrans,CblasNoTrans,m,n,m,1.,*C,m,*P,n,1.,*mat,n);
    double grad0[h]={};
    for(int i=0;i<n;i++)for(int j=0;j<m;j++){
        double b=(i<m?-.5:.5)*Q[j][i]-P[j][i];
        for(int k=0;k<D;k++){
            auto f=grad[i*D+k];
            grad0[i*D+k]+=mat[j][i]*f[j]+b*f[m+j];
        }
    }
    for(int j=0;j<h;j++)for(int i=0;i<h;i++)g[i]+=grad0[j]*A0[j][i];
    sign=s0*copysign(1.,total);cancel=abs(total)/absolute;
    v+=log0+peak+log(abs(total));
    return true;
}
