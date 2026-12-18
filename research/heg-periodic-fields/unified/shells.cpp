// Charge and spin shell powers and Cartesian first derivatives for N=14.
#include <complex>
using namespace std;
extern "C" void powers(int count, double k, double*x, double*out){
 using C=complex<double>;
 #pragma omp parallel for if(count>1)
 for(int row=0;row<count;row++){
  C phase[14][3][7];
  for(int i=0;i<14;i++)for(int d=0;d<3;d++){
    C*t=phase[i][d]+3;t[0]=1;t[1]=polar(1.,k*x[row*42+3*i+d]);
    for(int j=2;j<=3;j++)t[j]=t[j-1]*t[1];
    for(int j=1;j<=3;j++)t[-j]=conj(t[j]);
  }
  for(int a=0;a<=3;a++)for(int b=-3;b<=3;b++)for(int c=-3;c<=3;c++){
    int n=a*a+b*b+c*c;
    if(!(a>0||b>0||(b==0&&c>0))||n>13)continue;
    int l=n-1-(n>7);
    C v[14],charge=0,spin=0;
    for(int i=0;i<14;i++){
      auto p=phase[i];v[i]=p[0][a+3]*p[1][b+3]*p[2][c+3];
      charge+=v[i];spin+=(i<7?v[i]:-v[i]);
    }
    for(int s=0;s<2;s++){
      C u=s?spin:charge;
      double*o=out+43*(row*24+12*s+l);
      o[0]+=norm(u)-14;
      for(int i=0;i<14;i++){
        double h=(s&&i>=7?2:-2)*k*imag(v[i]*conj(u));
        o[3*i+1]+=h*a;o[3*i+2]+=h*b;o[3*i+3]+=h*c;
      }
    }
  }
 }
}
