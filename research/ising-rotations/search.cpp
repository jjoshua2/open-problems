// Proposal code only. Angles t chosen by checkerboard colour and degree, p and q uniform.
#include <algorithm>
#include <cmath>
#include <complex>
using namespace std;
using C = complex<double>;
extern "C" double energy(int s,double h,const double *x) {
    double p=x[6], q=x[7], P=cos(p),Q=cos(q),R=sin(q),score=0;
    int count[4][4][2]={};
    for(int r=0;r<s;r++)for(int c=0;c<s;c++){
        int a=min(3,min(r,s-1-r)), b=min(3,min(c,s-1-c));
        count[min(a,b)][max(a,b)][(r+c)%2]++;
    }
    auto valid=[=](int i){return 0<=i && i<s*64 && i%64<s;};
    int D[]={-64,64,-1,1};
    auto deg=[=](int i){return 4-(i/64==0 || i/64==s-1)-(i%64==0 || i%64==s-1);};
    for(int u=0;u<4;u++) for(int v=u;v<4;v++)for(int black=0;black<2;black++){
        int mult=count[u][v][black];
        if(!mult) continue;
        int root=64*u+v, B[4],A[8],nb=0,na=0,mask[8]={};
        for(int d:D) if(valid(root+d)){
            for(int e:D) if(valid(root+d+e) && d+e!=0){
                int a=root+d+e, k=0;
                while(k<na && A[k]!=a) k++;
                if(k==na) A[na++]=a;
                mask[k]|=1<<nb;
            }
            B[nb++]=root+d;
        }
        double t=x[3*black+deg(root)-2];
        double sum=0;
        if(!black){
            double sine[4][9],prob[8][2];
            for(int k=0;k<na;k++) for(int a=0;a<2;a++)
                prob[k][a]=(1+(2*a-1)*sin(x[deg(A[k])-2]))*.5;
            for(int b=0;b<nb;b++) for(int j=-4;j<=4;j++)
                sine[b][j+4]=sin(x[deg(B[b])+1]+p*j);
            double weight[]={0.5*(1-sin(t)),cos(t),0.5*(1+sin(t))};
            for(int y=0;y<(1<<na);y++) {
                double w=1;
                int offset[4]={4,4,4,4};
                for(int k=0;k<na;k++) {
                    int bit=(y>>k)&1;
                    w*=prob[k][bit];
                    for(int b=0;b<nb;b++) if(mask[k]>>b&1) offset[b]+=2*bit-1;
                }
                for(int z=-1;z<=1;z++) {
                    C g=1,f=h;
                    for(int b=0;b<nb;b++){
                        double n=z?1:P, m=sine[b][offset[b]+z];
                        C a(n*Q,m*R), j(n*R,-m*Q);
                        f=f*a+g*j;
                        g*=a;
                    }
                    sum+=w*weight[z+1]*(z?-z*f.imag():f.real());
                }
            }
        }else{
            double pw[4][3],co[]={1,P,cos(2*p)},si[9];
            for(int k=0;k<nb;k++) {
                double a=x[deg(B[k])-2];
                pw[k][0]= 0.5*R*cos(a);
                pw[k][1]= Q;
                pw[k][2]=-0.5*R*cos(a);
            }
            for(int j=-4;j<=4;j++) si[j+4]=sin(p*j);
            int limit=1; for(int k=0;k<nb;k++)limit*=3;
            for(int m=0;m<limit;m++){
                int z[4],l=m,off=4;
                C g=polar(1.,t);
                double w=1;
                for(int k=0;k<nb;k++){
                    z[k]=l%3-1; l/=3; off+=z[k];
                    w*=pw[k][z[k]+1];
                    if(!z[k])g*=C(P,sin(p)*sin(x[deg(B[k])-2]));
                }
                for(int k=0;k<na;k++){
                    int j=0;
                    for(int b=0;b<nb;b++) if(mask[k]>>b&1) j+=z[b];
                    w*=co[abs(j)];
                }
                sum+=h*w*(g.real()+si[off]);
            }
        }
        score+=sum*mult;
    }
    return -score/(s*s);
}
