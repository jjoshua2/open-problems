// Compiled by build.py for a single (n,D) cell. All lengths are scaled by rs.
#include <cblas.h>
#include "cusp.h"
extern "C" {
void dgetrf_(int*,int*,double*,int*,int*,int*);
void dgetri_(int*,double*,int*,int*,double*,int*,int*);
}
struct Trial:Box<D>{
 double r,*p,*site,*grid;
 int order;
 Trial(double rs,double*param,double*sites,int nq,double*q):Box<D>(::n),r(rs),p(param),site(sites),grid(q),order(nq){}
 double A0[h][h],B0[h],M[h][h],mat[m*2][m*2],orb[m*2][m*2],grad[h][m*2],dd[m*2][m*2],F[h][m*2],R[h][m*2];
 // Angular integrands are signed. Retry an ill-conditioned pencil with a different exact rule.
 bool integrate(int count,double*q,bool full,bool flow,double*g,double&lap,double&sign,double&v,double&cancel){
    double weights[m+3],vec[m+3][h],tr[m+3],peak=-INFINITY;
    for(int l=0;l<count;l++){
        double t=q[2*l],a=log(q[2*l+1]),s=1;
        for(int i=0;i<n;i++){
            copy_n(orb[i],m,mat[i]);
            for(int j=m;j<n;j++)mat[i][j]=orb[i][j]*((i<m?0.:1.)-t);
        }
        // LAPACK sees the transpose of the row-major matrix.
        int N=n,info,piv[m*2],sz=64*n;
        double work[128*m];
        dgetrf_(&N,&N,*mat,&N,piv,&info);
        if(info)return false;
        double lo=INFINITY,hi=0;
        for(int i=0;i<n;i++){
            double b=mat[i][i];a+=log(abs(b));
            lo=min(lo,abs(b));hi=max(hi,abs(b));
            if((b<0)!=(piv[i]!=i+1))s=-s;
        }
        if(lo<1.e-13*hi && order>1)return false;
        dgetri_(&N,*mat,&N,piv,work,&sz,&info);
        if(info)return false;
        peak=max(peak,a);
        double *u=vec[l],b=0;
        if(full && flow){
            for(int i=0;i<h;i++)for(int j=0;j<n;j++)R[i][j]=grad[i][j]*(j<m?1.:(i/D<m?0.:1.)-t);
            cblas_dgemm(CblasRowMajor,CblasNoTrans,CblasNoTrans,h,n,n,1.,*R,n,*mat,n,0.,*F,n);
        }
        for(int i=0;i<n;i++){
            double z=0,coef=(i<m?0.:1.)-t,c[3]={};
            for(int j=0;j<n;j++){
                double y=mat[j][i]*(j<m?1.:coef);
                if(full)z+=dd[i][j]*y;
                if(!(full&&flow))for(int a=0;a<D;a++)c[a]+=grad[D*i+a][j]*y;
            }
            for(int a=0;a<D;a++){
                int e=D*i+a;u[e]=full&&flow?F[e][i]:c[a];
                if(full&&flow)z+=B0[e]*u[e];
            }
            b+=z;
        }
        // Direct determinant Laplacian. Same-row products cancel analytically.
        if(full&&flow)for(int i=0;i<h;i++)for(int j=0;j<i/D*D;j++)
            b+=2*M[i][j]*(u[i]*u[j]-F[i][j/D]*F[j][i/D]);
        tr[l]=b;
        weights[l]=a; vecsign[l]=s;
    }
    double sum=0,norm=0,kin=0,u[h]={};
    for(int l=0;l<count;l++){
        double w=vecsign[l]*exp(weights[l]-peak);
        sum+=w;norm+=abs(w);kin+=w*tr[l];
        for(int i=0;i<h;i++)u[i]+=w*vec[l][i];
    }
    if(!sum)return false;
    sign=copysign(1.,sum);v+=peak+log(abs(sum));cancel=abs(sum)/norm;
    double gg=0;
    for(int i=0;i<h;i++){
        double z=0;
        if(flow)for(int j=0;j<h;j++)z+=u[j]*A0[j][i];
        else z=u[i];
        z/=sum;g[i]+=z;gg+=z*z;
    }
    lap+=kin/sum-gg;
    return true;
 }
 double vecsign[m+3];
 void eval(const double*x,double*out,bool full){
    double*g=out+5,*feat=nullptr,y[h],z=0,lap=0,sg=1,cancel=1;
    fill_n(g,h,0.);
    bool flow=D==2||p[102]!=0||p[95]!=0||p[96]!=0;
    if constexpr(D==2){
       // TRI
    }else{
       copy_n(x,h,y);
       if(flow){
          fill_n(B0,h,0.);
          for(int a=0;a<h;a++){fill_n(A0[a],h,0.);A0[a][a]=1;}
          for(int i=0;i<n;i++)for(int j=0;j<i;j++){
             double v[D],t=delta(x+i*D,x+j*D,v);
             if(t>=9)continue;
             double w=1-t/9,a=p[95]+p[96]*t,f=a*w*w*w;
             double b=2*w*w*(p[96]*w-a/3),c=4*w*(2*a/27-2*p[96]*w/3);
             for(int l=0;l<D;l++){
                int I=i*D+l,J=j*D+l;
                y[I]+=v[l]*f;y[J]-=v[l]*f;
                double e=2*((D+2)*b+t*c)*v[l];B0[I]+=e;B0[J]-=e;
                for(int u=0;u<D;u++){
                    double d=(u==l?f:0)+v[l]*v[u]*b;
                    A0[I][i*D+u]+=d;A0[I][j*D+u]-=d;A0[J][j*D+u]+=d;A0[J][i*D+u]-=d;
                }
             }
          }
       }
    }
    if(p[102]!=0)patch(*this,r,p[102],p[103],x,y,A0,B0);
    if(full&&flow)cblas_dgemm(CblasRowMajor,CblasNoTrans,CblasTrans,h,h,h,1.,*A0,h,*A0,h,0.,*M,h);
    double cut=n==128?sq(9.4):L*L/4;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
       double v[D],t=delta(y+i*D,site+j*D,v),w=t/cut,a=p[0];
       if(w>=1){orb[i][j]=dd[i][j]=0;for(int b=0;b<D;b++)grad[D*i+b][j]=0;continue;}
       double f=exp(-.5*a*t),b=0,c=0;
       if(D==2){
          double dx=y[i*D]-site[j*D]-v[0],dy=y[i*D+1]-site[j*D+1]-v[1];frac(dx,dy);
          if((lround(dx/(n==128?1.:L))+lround(p[101])*lround(dy/(n==128?1.:L)))%2)f=-f;
       }
       if(w>.64){
          double u=(1-w)/.36,jac=-1/(.36*cut);
          w=u*u*u*(10+u*(-15+6*u));b=30*sq(u*(1-u))*jac;c=60*u*(1-u)*(1-2*u)*jac*jac;
       }else w=1;
       orb[i][j]=f*w;
       double r1=f*(2*b-a*w),r2=f*(4*c-4*a*b+a*a*w);
       if constexpr(D==3){
          // Softer radial virtual on every site. Same taper, independent precision.
          if(p[97]!=0){
             double av=.55*a, fv=p[97]*exp(-.5*av*t);
             orb[i][j]+=fv*w;
             r1+=fv*(2*b-av*w);r2+=fv*(4*c-4*av*b+av*av*w);
          }
       }
       for(int l=0;l<D;l++)grad[D*i+l][j]=r1*v[l];
       if(full){
          double q=0;
          if(flow)for(int l=0;l<D;l++)for(int u=0;u<D;u++)
             q+=M[i*D+l][i*D+u]*((l==u?r1:0)+r2*v[l]*v[u]);
          else q=D*r1+t*r2;
          dd[i][j]=q;
       }
    }
    if constexpr(D==3){
        // Symmetric mixing with the eight nearest sites of the opposite color.
        if(p[98]!=0){
            double mix[2*m][2*m]={};
            for(int j=0;j<n;j++)for(int l=0;l<n;l++){
                double v[D];
                if(delta(site+j*D,site+l*D,v)<sq(L/3)*.8)
                    mix[j][l]=(j==l?1:p[98]/sqrt(8.));
            }
            auto apply=[&](int rows,double*x){
                cblas_dgemm(CblasRowMajor,CblasNoTrans,CblasNoTrans,rows,n,n,1.,x,n,*mix,n,0.,*R,n);
                copy_n(*R,rows*n,x);
            };
            apply(n,*orb);apply(h,*grad);
            if(full)apply(n,*dd);
        }
    }
    if(!integrate(order,grid,full,flow,g,lap,sg,z,cancel)){
        if(order==1||!integrate(order+1,grid+2*order,full,flow,g,lap,sg,z,cancel)){
           out[0]=-INFINITY;out[1]=out[2]=out[3]=out[4]=0;if(order>1)out[3]=NAN;return;
        }
    }
    // PAIR
    z+=correction<D>(n,L,D==2,x,p+2*k+1,g,lap,full);
    out[0]=z;out[1]=sg;out[2]=lap;out[3]=cancel;out[4]=0;
 }
};
extern "C" void batch(int rows,double rs,double*p,double*s,int order,double*q,double*x,double*y,int mode){
 #pragma omp parallel
 {
    auto a=new Trial(rs,p,s,order,q);
    #pragma omp for schedule(static)
    for(int i=0;i<rows;i++){
        a->eval(x+i*h,y+i*(h+5),mode>0);
        if(mode==2)y[i*(h+5)+4]=1e6*a->energy(x+i*h)/(n*rs);
    }
    delete a;
 }
}
