"""Fully polarized BCC54, twist 100. Projection with a spin winding along x returns Gamma."""
from bridge_wc import *
import subprocess,solve
def build():
    d={};exec(Path('response/build.py').read_text().split('exec(code,')[0],d)
    head=d['head'].replace('i<n/2','i<n').replace('j<n/2','j<n')
    s=Path('lattice/fermion.cpp').read_text().replace('#include "periodic.h"','#include "periodic.h"\n'+head)
    s=s.replace('M=32','M=54').replace('m(size/2)','m(size)').replace('double det(','bool full=true;double det(')
    s=s.replace('z+=det(x,1,g,lap,sign,p[0]);','').replace('val+=det(x,1,tmp,l,sgn,p[0]+t*dh);','')
    s=s.replace('if(D==2){\n             double s=',"""if(D==3&&lround((x[l*D]-pos[0]-v[0])/L)%2!=0)f=-f;
          if(D==2){
             double s=""")
    s=s.replace('    return z;\n }\n void chain','    return z+correction<D>(n,L,false,x,p+2*k+1,g,lap,full);\n }\n void chain')
    s=s.replace('    double g[H],q[H]', '    full=false;double g[H],q[H]').replace('          double g2=0;', '          full=true;l=eval(x,g,lap,sign);full=false;double g2=0;')
    s=s.replace(' Model<D> m(n,r,p,site);int h=n*D;', ' int h=n*D;').replace(' for(int i=0;i<rows;i++){',' for(int i=0;i<rows;i++){Model<D> m(n,r,p,site);')
    assert 'correction<D>(n,L,false' in s and 'lround((x' in s and 'z+=det' not in s
    subprocess.run('g++ -Ilattice -std=c++17 -march=native -O3 -fopenmp -fPIC -shared -fno-math-errno -x c++ - -o winding/bcc54.so'.split(),input=s,text=True,check=True)
def model():
    m=Parent('X90');m.lib=ct.CDLL('./winding/bcc54.so')
    m.lib.fermion.argtypes=fn.argtypes;m.lib.fermion.restype=None
    m.activate(m.alt)
    p=m.alt.copy()
    p[7:13]=p[18:23]=p[26:33]=p[41:46]=p[49:56]=p[59:66]=0.
    return m,p
def check(m,p):
    x=m.s.x+np.random.default_rng(6765).normal(size=(54,3))*.33;v=m.ev(p,x)[0]
    t=x.copy();t[[0,28]]=t[[28,0]]
    cases=[t,x+m.s.L.sum(0)/6]
    for i in range(3):
        y=x.copy();y[0]+=m.s.L[i];cases.append(y)
    z=m.ev(p,np.array(cases))
    assert abs(z[:,0]-v[0]).max()<1e-7 and np.array_equal(z[:,2]*v[2],[-1,1,-1,1,1]),z[:,2]*v[2]
    def fd(h):
        t=x.ravel();d=np.eye(162)*h;l,r=np.split(m.ev(p,np.r_[t+d,t-d]),2)
        return np.r_[np.trace(l[:,3:]-r[:,3:]),l[:,0]-r[:,0]]/(2*h)
    err=abs((4*fd(.00005)-fd(.0001))/3-np.r_[v[1],v[3:]])
    assert err.max()<.001,err.max()
    return dict(symmetry=abs(z[:,0]-v[0]).max(),lap=err[0],grad=err[1:].max())
def run():
    m,p=model();test=check(m,p);print('check',test,flush=True)
    stats=[]
    for k in range(4):
        spec=[262001000+100*k,*([10,240,1200,5] if k<3 else [16,560,2800,6])]
        y=m.draw(p,*spec);s=desc(y);stats.append(dict(spec=spec,p=p,stats=s));print(k,s,flush=True)
        if k==3:
            np.save(cache/'bcc54',y);break
        x=y[:,:,7:].reshape(-1,162);E=y[:,:,5].ravel()
        a,z=m.s.evaluate(p,x,True);z=z[:,:7];f=z[:,:,0]
        assert abs(y[:,:,0].ravel()-a[:,0]).max()<1.e-7
        b=f.T@(E-E.mean())/len(E);g=z[:,:,1:];G=m.K*(g@g.transpose(0,2,1)).mean(0)
        t=-solve.fit(G,b,.015);t*=min(.85,.32/max(1.e-9,np.std(f@t)))
        p=p.copy();p[:7]+=t
    store('bcc54',dict(history=stats,checks=test,final=check(m,p)))
if __name__=='__main__':build();run()
