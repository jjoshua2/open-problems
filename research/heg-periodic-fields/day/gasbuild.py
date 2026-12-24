"""Compile real closed inversion-pair plane waves in place of the site orbitals."""

import subprocess
from compile2 import replace, source


def build(n, capped=False):
    s = source(n)
    i = s.index("    double cut=n==128?")
    j = s.index("    if(!integrate(order,grid", i)
    s = (
        s[:i]
        + """
    const int majority=lround(p[99]);
    for(int i=0;i<n;i++)for(int j=0;j<n;j+=2){
        if((i<majority)!=(j<majority)){
            for(int l=j;l<=j+1;l++)
                orb[i][l]=dd[i][l]=grad[2*i][l]=grad[2*i+1][l]=0.;
            continue;
        }
        const double kx=site[j],ky=site[j+1],t=kx*y[2*i]+ky*y[2*i+1];
        double a=cos(t),b=sin(t);
        orb[i][j]=a;orb[i][j+1]=b;
        grad[2*i][j]=-b*kx;grad[2*i+1][j]=-b*ky;
        grad[2*i][j+1]=a*kx;grad[2*i+1][j+1]=a*ky;
        if(full){
            double d=kx*kx*M[2*i][2*i]+2*kx*ky*M[2*i][2*i+1]+ky*ky*M[2*i+1][2*i+1];
            dd[i][j]=-d*a;dd[i][j+1]=-d*b;
        }
    }
"""
        + s[j:]
    )
    s = replace(s, "(i<m?0.:1.)-t", "1.", 2)
    s = replace(s, "(i/D<m?0.:1.)-t", "1.")
    s = replace(s, "s=(i<m)==(j<m)?1.:-1.,grad", "s=1.,grad")
    suffix = "cap" if capped else ""
    if capped:
        from ceiling import patch
        s = patch(s, n)
    subprocess.run(
        "/usr/bin/g++ -Irelease -std=c++17 -O3 -march=native -fopenmp -fno-math-errno -shared -fPIC -x c++ - -lopenblas -o".split()
        + [f"work/day/gas{suffix}{n}.so"],
        input=s,
        text=True,
        check=True,
    )


if __name__ == "__main__":
    for n in (64, 128):
        build(n)
