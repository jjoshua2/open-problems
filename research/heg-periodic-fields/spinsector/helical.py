"""Single complex determinant. The fixed-Sz projection of equatorial 120-degree orbitals."""
import subprocess
from three import *
def build():
    s=source()
    i=s.index(' double det(');j=s.index('    return logabs;',i)
    block=s[i:j]
    a=block.index('    int off');b=block.index('    double DD')
    block=' double phase,imagH,phaseK,ip[256];\n'+block[:a]+'''    int off=0,m=n;phase=0.;imagH=0.;phaseK=0.;
    if(full)fill_n(ip,h,0.);
    const C helix[3]={C(1,0),C(-.5,sqrt(.75)),C(-.5,-sqrt(.75))};
'''+block[b:]
    block=block.replace('double DD','C DD').replace('double f=exp(-.5*a*t);','C f=exp(-.5*a*t)*(i<up?helix[0]:helix[int(site[216+j])]);')
    block=block.replace('sign=-sign;', 'phase+=pi;').replace('if(z<0)phase+=pi;','phase+=arg(z);')
    block=block.replace('double z=A','C z=A').replace('double inv=1/z','C inv=1./z').replace('double b=A[l][i];if(!b)','C b=A[l][i];if(b==C(0))')
    block=block.replace('double F[','C F[').replace('double z=-F','C z=-F')
    block=block.replace('g[l]+=f[i]*A0[id][l];','{g[l]+=real(f[i])*A0[id][l];if(full)ip[l]+=imag(f[i])*A0[id][l];}')
    block=block.replace('if(full)lap+=f[i]*B0[id];','if(full){lap+=real(f[i])*B0[id];imagH+=imag(f[i])*B0[id];}')
    block=block.replace('lap+=(i==j?1.:2.)*dot*z;', 'lap+=(i==j?1.:2.)*dot*real(z);imagH+=(i==j?1.:2.)*dot*imag(z);')
    block+='    if(full){for(int l=0;l<h;l++)phaseK+=sq(ip[l]);lap-=phaseK;}\n'
    s=s[:i]+block+s[j:]
    s=s.replace('z+=det(y,1,g,lap,sign,p[0]);','')
    s=s.replace('double*y=Y+i*(3+h);','double*y=Y+i*(5+h);')
    s=s.replace('F?F+25*(h+1)*i:nullptr);','''F?F+25*(h+1)*i:nullptr);
       y[2]=m.phase;y[h+3]=m.imagH;y[h+4]=m.phaseK;
       for(int l=0;l<h;l++)y[h+3]+=2*y[3+l]*m.ip[l];''')
    s=s.replace('out[1]=sign;','out[1]=phase;').replace('out[3]=K*g2;', 'out[3]=K*(g2+phaseK);')
    subprocess.run('g++ -std=c++17 -march=native -O3 -fcx-limited-range -fopenmp -fno-math-errno -fPIC -shared -x c++ - -o spinsector/helix.so'.split(),input=s,text=True,check=True)
def phasecheck():
    m=Trial108('spiral')
    x=m.initial(74,2)[0];v=m.ev(x)[0]
    # Apply FD directly to the complex amplitude ratio to include the phase kinetic coefficient.
    def fd(h):
        z=m.ev(np.r_[x.ravel()+h*np.eye(216),x.ravel()-h*np.eye(216)])
        return np.expm1((z[:,0]-v[0])+1j*(z[:,2]-v[2])).sum()/h**2
    lap=v[1]+v[3:219]@v[3:219]+1j*v[219]
    e=abs((4*fd(.0007)-fd(.0014))/3-lap)
    w=x.copy();w[[0,1]]=w[[1,0]]
    a,b=m.ev(np.stack([w,x+fc.a[0]]))
    assert abs(np.cos(a[2]-v[2])+1)<1.e-7
    assert abs(np.cos(b[2]-v[2])-1)<1.e-7 and abs(v[0]-b[0])<1.e-6
    print('complex',e,lap,flush=True)
    assert e<.002
    save('phasecheck',dict(fd=e,real=lap.real,imag=lap.imag,common=abs(v[0]-b[0])))
if __name__=='__main__':
    build();phasecheck();sample('spiral',params=(10,300,1950,6))
