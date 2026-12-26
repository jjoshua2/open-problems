// SPDX-License-Identifier: Apache-2.0
// Specialization for sc 14 balanced at Gamma. Include files are assembled
// by paired14.py from the existing polynomial, field and determinant kernels.
#include "primitives.h"
#include <omp.h>
#include <limits>

struct Model : Node<3> {
    const double *node0,*node1,*field0,*field1,*shell,*star;
    int count;
    const double *tri;
    Model(const double *params, int count, const double *tri):
        Node<3>(14,7,30.,params), node0(params+36), node1(node0+27),
        field0(node1+27), field1(field0+57), shell(field1+57),
        star(shell+3), count(count), tri(tri) {}

    // Add the two spin species of shell powers to both fields and the
    // reciprocal triples to the second. Charge gradient of Re(rho_1 rho_2 rho_3)
    // uses the product of the other two densities, including repeated legs.
    void fields(const double *x, double *a, double *b) {
        field<3,true>(14,7,k,6,x,field0,a);
        field<3,true>(14,7,k,6,x,field1,b);
        a[0]+=field0[56];
        b[0]+=field1[56];
        C phase[128][14],rho[512]={},sen[512]={};
        int shellidx=-1, prev=0;
        int j=0;
        for(const auto &w:waves){
            if(w.m>13) break;
            if(w.m!=prev){++shellidx;prev=w.m;}
            for(int i=0;i<n;i++){
                auto y=x+3*i;
                C t=phase[j][i]=polar(1.,w.k[0]*y[0]+w.k[1]*y[1]+w.k[2]*y[2]);
                rho[j]+=t;
                rho[256+j]+=i<u?t:-t;
            }
            for(int s=0;s<2;s++){
                C z=rho[j+256*s];
                rho[j+256*s+128]=conj(z);
                int m=32+shellidx+12*s;
                double A=field0[m], B=field1[m], power=norm(z)-n;
                a[0]+=A*power; b[0]+=B*power;
                a[1]-=2*k*k*w.m*A*power;
                for(int i=0;i<n;i++){
                    double d=-2*imag(phase[j][i]*conj(z))*(s && i>=u?-1:1);
                    for(int l=0;l<3;l++){
                        a[2+3*i+l]+=A*w.k[l]*d;
                        b[2+3*i+l]+=B*w.k[l]*d;
                    }
                }
            }
            ++j;
        }
        for(int v=0;v<count;v++){
            auto t=tri+4*v;
            int i=t[0],q=t[1],l=t[2];
            C z=t[3]*rho[i],f=rho[q]*rho[l];
            b[0]+=real(z*f);
            sen[i]+=t[3]*f;sen[q]+=z*rho[l];sen[l]+=z*rho[q];
        }
        for(int t=0;t<j;t++){
            C A=sen[t]+conj(sen[128+t]), B=sen[256+t]+conj(sen[384+t]);
            if(A==C{} && B==C{})continue;
            for(int i=0;i<n;i++){
                double d=-imag(phase[t][i]*(i<u?A+B:A-B));
                for(int l=0;l<3;l++) b[2+3*i+l]+=d*waves[t].k[l];
            }
        }
        // Only A needs its Laplacian, B is used by a Dirichlet-form shift.
        for(auto f:{a,b}){
            double t=f[0]/6., h=1+pow(t,6), slope=pow(h,-7./6);
            f[0]*=pow(h,-1./6);
            double norm2=0;
            for(int i=2;i<44;i++){norm2+=sq(f[i]);f[i]*=slope;}
            f[1]=slope*(f[1]-7*pow(t,5)*norm2/(6*h));
        }
    }

    void stars(const double *x,double *b) {
        double F[26][43];
        constexpr int ids[]={0,1,2,3,4,5,6,7,8,10,11};
        double r=sqrt(3.)/2*cbrt(8*pi/3);
        moment::run<3>(14,1,L,sqrt(2*pi/sqrt(3.)),3.3,1.,x,*F);
        moment::run<3>(14,1,L,r,2.4,2.4-r,x,F[13]);
        double t=shell[2]+shell[0]*F[0][0]+shell[1]*F[1][0];
        double den=1+2*t+2*t*t, d=(1+2*t)/den;
        b[0]+=.5*log(den);
        for(int i=1;i<43;i++) b[i+1]+=d*(shell[0]*F[0][i]+shell[1]*F[1][i]);
        double y[43]={star[22]};
        for(int j=0;j<22;j++)
            for(int i=0;i<43;i++)y[i]+=star[j]*F[ids[j%11]+13*(j/11)][i];
        double h=1/hypot(1.,y[0]), u=y[0]*h;
        b[0]+=asinh(y[0])+u*u*u/6;
        for(int i=1;i<43;i++)b[i+1]+=y[i]*h*(1+.5*u*u*h*h);
    }

    // Out = log(P),log(S),sign(P),sign(S),T_P,T_S^IBP,B_P,B_S^IBP,
    // cross local, u, |du|^2 K, V, g_P[42],g_S[42]. Logs and gradients in rs units.
    void point(const double *x,double *out,bool needV){
        constexpr double K=5.e5/(14*30*30);
        double g[42],o[6]={},A[44]={},B[44]={},P[45],Q[45];
        double base=this->eval(x,g,needV?o:nullptr);
        this->template det<true>(x,node0,P);
        this->template det<true>(x,node1,Q);
        fields(x,A,B);stars(x,B);
        out[0]=base+A[0]+P[0];out[1]=base+B[0]+Q[0];out[2]=P[1];out[3]=Q[1];
        double pp=0,qq=0,ss=0,cross=0,pen=0;
        for(int j=0;j<42;j++){
            double a=g[j]+A[j+2], p=a+P[j+3], q=a+Q[j+3], d=B[j+2]-A[j+2];
            out[12+j]=p; out[54+j]=q+d;
            pp+=p*p;qq+=q*q;ss+=sq(q+d);pen+=d*d;cross+=(p-q)*d;
        }
        double tp=-K*(o[2]+A[1]+P[2]+pp);
        double tq=-K*(o[2]+A[1]+Q[2]+qq);
        out[4]=tp;out[5]=tq+K*pen;
        out[6]=tp-K*pp;out[7]=out[5]-K*ss;
        out[8]=tp-tq-K*cross;
        out[9]=B[0]-A[0];out[10]=K*pen;
        out[11]=1.e6*o[4]/(14*30.);
    }
};

constexpr int stride14=96;
extern "C" void points14(const double *params,int count,const double *tri,
                         int rows,const double *x,double *y) {
    Model model(params,count,tri);
    #pragma omp parallel for schedule(static)
    for(int i=0;i<rows;i++)model.point(x+42*i,y+stride14*i,true);
}
