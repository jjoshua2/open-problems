// Fused value, gradient and Laplacian for the selected four-width correction.
// All derivatives here are with respect to dimensionless spacing coordinates.
template<int D> double correction(int n,int u,double k,const double*x,const double*p,
                                  double*grad,double &lap,bool second){
 double v=p[55],h=0,du[H]={};
 for(int i=0;i<n;i++){
 double s[M][D],c[M][D],t[M]={},tr[M]={},q[M]={};int spin[M];
 for(int j=0;j<n;j++)if(i!=j){
 spin[j]=(i<u)!=(j<u);
 for(int a=0;a<D;a++){
 double z=k*(x[i*D+a]-x[j*D+a]);
 s[j][a]=sin(z)/k;c[j][a]=cos(z);t[j]+=(1-c[j][a])/(k*k);
 tr[j]+=c[j][a];q[j]+=sq(s[j][a]);}}
 int block=0;
 for(double w:{.48,.68,.95,1.35}){
 double b=1/(w*w);auto a=p+11*block++;double z[2][D]={},f[M],J[2][D][D]={};
 for(int j=0;j<n;j++)if(i!=j){
 f[j]=exp(-b*t[j]);for(int l=0;l<D;l++)z[spin[j]][l]+=f[j]*s[j][l];}
 for(int j=0;j<n;j++)if(i!=j){
 int r=spin[j];double m=a[5+r],w0=.5*a[r],dot=0,V[D],lg=b*(b*q[j]-tr[j]);
 for(int l=0;l<D;l++){
 V[l]=m*(z[r][l]-f[j]*s[j][l])+a[7]*z[1-r][l];
 dot+=s[j][l]*V[l];
 if(second){
 h+=4*f[j]*V[l]*s[j][l]*(lg-k*k-2*b*c[j][l]);
 for(int d=0;d<D;d++){
 double y=f[j]*((l==d?c[j][l]:0)-b*s[j][l]*s[j][d]);
 J[r][l][d]+=y;h-=2*m*y*y;}}}
 v+=f[j]*(w0+dot);h+=2*w0*f[j]*lg;
 for(int l=0;l<D;l++){
 double y=f[j]*(2*c[j][l]*V[l]-b*s[j][l]*(w0+2*dot));
 du[i*D+l]+=y;du[j*D+l]-=y;}
 }
 if(second)for(int l=0;l<D;l++)for(int d=0;d<D;d++){
 double A=J[0][l][d],B=J[1][l][d];h+=2*(a[5]*A*A+a[6]*B*B+2*a[7]*A*B);}
 }
 }
 double y=tanh(v),slope=1-y*y;
 for(int j=0;j<n*D;j++){grad[j]+=slope*du[j];h-=2*y*sq(du[j]);}
 lap+=slope*h;return y;
}
