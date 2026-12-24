s=open('sjb.cpp').read()
a0=s.index("      if(tri)for(int k=0;k<NB;k++){double a=0,b=0,c=0;\n        #pragma omp simd reduction(+:a,b,c)\n        for(int j=j0;j<j0+m;j++){double x=xx[j],q=x<1?x-1:0.,f=q*q*q;for(int l=0;l<k;l++)f*=x;a+=f*dx[j]")
a1=s.index("    g[3*i]=gx;g[3*i+1]=gy")
vs=[f"{q}{k}" for k in range(4) for q in "abc"]
new="      if(tri){double "+",".join(v+"=0" for v in vs)+";\n        #pragma omp simd reduction(+:"+",".join(vs)+")\n        for(int j=j0;j<j0+m;j++){double x=xx[j],q=x<1?x-1:0.,f0=q*q*q,f1=f0*x,f2=f1*x,f3=f2*x,X_=dx[j],Y_=dy[j],Z_=dz[j];"
for k in range(4): new+=f"a{k}+=f{k}*X_;b{k}+=f{k}*Y_;c{k}+=f{k}*Z_;"
new+="}\n        double*v=&w.Vc[NB*s*3*n];"
for k in range(4): new+=f"v[{3*k}*n+i]=a{k};v[{3*k+1}*n+i]=b{k};v[{3*k+2}*n+i]=c{k};"
new+="}}\n"
s=s[:a0]+new+s[a1:]
b0=s.index("      if(tri)for(int k=0;k<NB;k++){const double*w0"); b1=s.index("    g[3*i]+=gx;g[3*i+1]+=gy")
new="      if(tri){const double*w0=&w.Wc[NB*s*3*n];"
for k in range(4):
    for a in range(3): new+=f"const double*p{k}{a}=w0+{3*k+a}*n,q{k}{a}=p{k}{a}[i];"
new+="\n        #pragma omp simd reduction(+:gx,gy,gz)\n        for(int j=j0;j<j0+m;j++){double x=xx[j],q=x<1?x-1:0.,xq=x<1?x:1.,ix=1/xq,X_=dx[j],Y_=dy[j],Z_=dz[j],q2=q*q,z=0,sx=0,sy=0,sz=0,e,a,b,c,xk=1;"
for k in range(4): new+=f"a=q{k}0-p{k}0[j];b=q{k}1-p{k}1[j];c=q{k}2-p{k}2[j];e=q2*q*xk;sx+=e*a;sy+=e*b;sz+=e*c;z+=q2*xk*(3+{k}*q*ix)*(a*X_+b*Y_+c*Z_);xk*=xq;"
new+="z*=ix/(Lc*Lc);gx+=sx+z*X_;gy+=sy+z*Y_;gz+=sz+z*Z_;}}}\n"
s=s[:b0]+new+s[b1:]
open('sjb.cpp','w').write(s)
