"""Specialize the earlier analytic sampler to 13 charge and spin shells and two backflow coordinates."""
import subprocess
from pathlib import Path
s=Path('return/native.cpp').read_text()
s=s.replace('double rc,p[8],','double rc,p[28],').replace('D==3?4:13','D==3?14:13')
s=s.replace('copy(params+32,params+40,p);','copy(params+41,params+69,p);')
a=s.index(' if(trial && trial[145])')
b=s.index(' for(int off:{0,u})',a)
s=s[:a]+'''
 for(int j=0;j<2;j++){
    if(j){
      for(int i=u;i<n;i++){rho-=2.*Z[i];Z[i]=-Z[i];}
    }
    double t=p[13*j+shell]*(norm(rho)-n);J+=t;lap-=2*t*v.m*k*k;
    for(int i=0;i<n;i++){double l=-2*p[13*j+shell]*imag(Z[i]*conj(rho));for(int a=0;a<D;a++)g[D*i+a]+=l*v.k[a];}
 }
 }
 if(p[26]||p[27])for(int a=0;a<D;a++){
  for(int i=0;i<n;i++)for(int j=0;j<i;j++){
    int I=i*D+a,K=j*D+a;
    C z=(p[26]+((i<u)==(j<u)?p[27]:-p[27]))*T[i][a][7]*T[j][a][5];
    double w=real(z);A[I][I]+=w;A[K][K]+=w;A[I][K]-=w;A[K][I]-=w;
    y[I]+=imag(z)/k;y[K]-=imag(z)/k;B[I]-=2*k*imag(z);B[K]+=2*k*imag(z);
  }
 }
'''+s[b:]
s+='''
extern "C" void features(int n,double c,int count,double *x0,double *out){
 const double L=cbrt(n*4*pi/3),k=2*pi/L;
 const int h=3*n+1;
 const int shell[]={-1,0,1,2,3,4,5,-1,6,7,8,9,10,11,12};
 #pragma omp parallel for
 for(int z=0;z<count;z++){
   double*x=x0+z*(h-1),*y=out+z*34*h;
   fill_n(y,34*h,0.);
   C T[M][3][7];
   for(int i=0;i<n;i++)for(int a=0;a<3;a++){
     auto v=T[i][a]+3;v[0]=1;v[1]=polar(1.,k*x[3*i+a]);v[-1]=conj(v[1]);
     for(int j=2;j<=3;j++){v[j]=v[j-1]*v[1];v[-j]=conj(v[j]);}
   }
   for(int a=0;a<=3;a++)for(int b=-3;b<=3;b++)for(int d=-3;d<=3;d++){
     int m=a*a+b*b+d*d;if((!a&&(b<0||(!b&&d<=0)))||m>14)continue;
     C rho=0,Z[M];
     for(int i=0;i<n;i++){Z[i]=T[i][0][a+3]*T[i][1][b+3]*T[i][2][d+3];rho+=Z[i];}
     for(int j=0;j<2;j++){
       if(j)for(int i=n/2;i<n;i++){rho-=2.*Z[i];Z[i]=-Z[i];}
       double*o=y+(j*13+shell[m])*h;
       *o+=norm(rho)-n;
       for(int i=0;i<n;i++){double l=-2*k*imag(Z[i]*conj(rho));o[1+i*3]+=a*l;o[2+i*3]+=b*l;o[3+i*3]+=d*l;}
     }
   }
   for(int i=0;i<n;i++)for(int j=0;j<i;j++){
     double r=0,d[3];for(int a=0;a<3;a++){double t=x[i*3+a]-x[j*3+a];d[a]=t-L*nearbyint(t/L);r+=sq(d[a]);}
     r=sqrt(r);if(r>=c)continue;
     double u=r/c,b=u-1,m[]={1+3*u,u*u,u*u*u,u*u*u*u},g[]={3,2*u,3*u*u,4*u*u*u};
     for(int l=0;l<8;l++){
       double sign=l>=4&&(i<n/2)!=(j<n/2)?-1.:1.;
       double*o=y+(26+l)*h;*o+=sign*b*b*b*m[l%4];
       double t=sign*b*b*(3*m[l%4]+b*g[l%4])/r/c;
       for(int a=0;a<3;a++){o[1+i*3+a]+=t*d[a];o[1+j*3+a]-=t*d[a];}
     }
   }
 }
}
'''
subprocess.run(['g++','-O3','-fno-math-errno','-march=native','-std=c++17','-shared','-fPIC','-fopenmp','-x','c++','-','-o','origins/gas3.so'],input=s,text=True,check=True)
# A second kernel for confirmation. With state-independent probability replace an all-electron
# proposal by a symmetric one-electron random walk. This remains a mixture of reversible kernels.
s=s.replace('bool rw=(it<0', '''if(it>=0 && uni(rng)<.10){
   int i=int(n*uni(rng));
   copy(x,x+h,z);
   for(int j=D*i;j<D*i+D;j++)z[j]=remainder(x[j]+step*1.8*noise(rng),L);
   double v=eval(z,q);
   if(log(uni(rng))<2*(v-l)){copy(z,z+h,x);copy(q,q+h,g);l=v;acc++;}
 }else{
 bool rw=(it<0''').replace('if(it>=0&&it%thin', '} if(it>=0&&it%thin')
subprocess.run(['g++','-O3','-fno-math-errno','-march=native','-std=c++17','-shared','-fPIC','-fopenmp','-x','c++','-','-o','origins/check3.so'],input=s,text=True,check=True)
# Even walkers near the two BCC sublattices. Odd walkers start uniformly.
s=s.replace('x[j]=scale*L*(uni(rng)-.5);','''{
 if(n!=54||D!=3||scale<.5)x[j]=L*(uni(rng)-.5);
 else {int i=j/3;int a=j%3;int u=(i/(a==0?9:a==1?3:1))%3;
       x[j]=remainder(L*(u+.5*(i>=27))/3+.25*noise(rng),L);}
 }''')
subprocess.run(['g++','-O3','-fno-math-errno','-march=native','-std=c++17','-shared','-fPIC','-fopenmp','-x','c++','-','-o','origins/initial3.so'],input=s,text=True,check=True)
