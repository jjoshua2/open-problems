// SPDX-License-Identifier: Apache-2.0
// Angular moments in spacing units. Use products of real and imaginary
// components so that no polar-angle branch or division by radius is needed.
#include <cmath>
#include <vector>
extern "C" void harmonics(int count,int N,const double* x,double* F,double* B){
    constexpr double pi=3.14159265358979323846;
    constexpr double width[3]={.28,.60,1.20};
    const double rho=std::sqrt(pi*N);
    const int m=2*N;
    std::vector<double> re(N*21),im(N*21);
    double fact[7]={1.};
    for(int k=1;k<=6;k++)fact[k]=fact[k-1]/std::sqrt(k);
    for(int t=0;t<count;t++,x+=m,F+=21,B+=m*21){
        std::fill(re.begin(),re.end(),0.);
        std::fill(im.begin(),im.end(),0.);
        for(int pass=0;pass<2;pass++){
            for(int i=1;i<N;i++)for(int j=0;j<i;j++){
                double dx=x[2*i]-x[2*j],dy=x[2*i+1]-x[2*j+1];
                dx-=std::nearbyint(dx);dy-=std::nearbyint(dy);
                for(int a=-2;a<=2;a++)for(int b=-2;b<=2;b++){
                    double u=rho*(dx+a),v=rho*(dy+b),r=u*u+v*v;
                    if(r*width[0]>52)continue;
                    for(int l=0;l<3;l++){
                        double w=width[l];
                        if(r*w>52)break;
                        double fac=std::sqrt(2*w),c=std::exp(-w*r),s=0,pc=0,ps=0;
                        for(int h=0;h<=6;h++){
                            int k=7*l+h;
                            double parity=h%2?-1.:1.;
                            if(pass==0){
                                re[21*i+k]+=c*fact[h];im[21*i+k]+=s*fact[h];
                                re[21*j+k]+=parity*c*fact[h];im[21*j+k]+=parity*s*fact[h];
                            }else{
                                double C=re[21*i+k]+parity*re[21*j+k],S=im[21*i+k]+parity*im[21*j+k];
                                double z=2*w*(C*c+S*s);
                                double gu=2*rho*fact[h]*(h*fac*(C*pc+S*ps)-u*z);
                                double gv=2*rho*fact[h]*(h*fac*(S*pc-C*ps)-v*z);
                                B[42*i+k]+=gu;B[42*j+k]-=gu;
                                B[42*i+21+k]+=gv;B[42*j+21+k]-=gv;
                            }
                            pc=c;ps=s;c=fac*(u*pc-v*ps);s=fac*(u*ps+v*pc);
                        }
                    }
                }
            }
        }
        for(int i=0;i<N;i++)for(int k=0;k<21;k++)
            F[k]+=re[21*i+k]*re[21*i+k]+im[21*i+k]*im[21*i+k];
    }
}
