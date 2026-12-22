"""Closed-shell transfer to 128 electrons at two fixed twists. New Ewald geometry."""
import tri_build as tri,inspect
from compete import *
import forecast128 as fc
def build():
    env=vars(tri).copy()
    exec(inspect.getsource(tri.build).split('    subprocess.run(')[0]+'    return s',env)
    s=env['build']();L=fc.L;inv=np.linalg.inv(L)
    assert np.min(1/np.linalg.norm(inv,axis=0))>2*7.58
    box=Path('lattice/periodic.h').read_text().replace('#pragma once','')
    box=box.replace('double q=(2*pi/L)*sqrt(i*i+(D==2?sq((2*j-i)/root3):j*j+k*k))',f'double q=2*pi*sqrt(sq(i*({inv[0,0]})+j*({inv[0,1]}))+sq(i*({inv[1,0]})+j*({inv[1,1]})))')
    i=box.index(' static inline void frac');j=box.index(' // Nearest',i)
    box=box[:i]+f'''
 static inline void frac(double& x,double& y){{
   double a=x,b=y;x=a*({inv[0,0]})+b*({inv[1,0]});y=a*({inv[0,1]})+b*({inv[1,1]});
 }}
 static inline void cart(double& x,double& y){{
   double a=x,b=y;x=a*({L[0,0]})+b*({L[1,0]});y=a*({L[0,1]})+b*({L[1,1]});
 }}
 '''+box[j:]
    i=box.index('frac(a,b);a-=');j=box.index('    cart(a,b)',i)
    box=box[:i]+'frac(a,b);a-=nearbyint(a);b-=nearbyint(b);\n'+box[j:]
    box=box.replace('2*pi/L*(j==0','2*pi*(j==0').replace('dx-=L*nearbyint(dx/L);dy-=L*nearbyint(dy/L);','dx-=nearbyint(dx);dy-=nearbyint(dy);')
    box=box.replace('sq(dx+L*(k+(D==2?.5*l:0)))+sq(dy+L*l*(D==2?.5*root3:1))',f'sq(dx+k*({L[0,0]})+l*({L[1,0]}))+sq(dy+k*({L[0,1]})+l*({L[1,1]}))')
    box=box.replace('H[64]','H[128]')
    for _ in range(2):
        i=s.index('    if(tri){u[1]*=');j=s.index('    double t=0;',i)
        s=s[:i]+'''    Box<D>::frac(u[0],u[1]);u[0]-=nearbyint(u[0]);u[1]-=nearbyint(u[1]);Box<D>::cart(u[0],u[1]);
'''+s[j:]
    s=s.replace('M=64,N=64,H=192','M=128,N=128,H=256').replace('A0[128][128],B0[128]','A0[256][256],B0[256]').replace('F[128][64],gy[128]','F[256][128],gy[256]').replace('l<128','l<256').replace('double y[128]','double y[256]').replace('S[64][3]','S[128][3]').replace('J[64][3]','J[128][3]').replace('D1[128]','D1[256]').replace('129','257').replace('n==64','n==128')
    # For localized orbitals use a smooth cutoff at 9.4, inside half of both heights.
    assert min(1/np.linalg.norm(inv,axis=0))>18.8
    s=s.replace('double y=4*t/(L*L);','double y=t/sq(9.4);').replace('jac=-4/(.36*L*L)','jac=-1/(.36*sq(9.4))')
    i=s.index('             double s=x[l*D]');j=s.index('          }',i)
    s=s[:i]+"""
             double b1=x[l*D]-pos[0]-v[0],b2=x[l*D+1]-pos[1]-v[1];
             Box<D>::frac(b1,b2);
             if((lround(b1)+lround(b2)*lround(p[101]))%2!=0)f=-f;
"""+s[j:]
    s=s.replace('#include "periodic.h"',box)
    assert "up<n&&uni" in s and "up!=64" not in s
    s+="""
extern "C" double testpot(double*x,double b){Box<2> cell(128,b);return cell.energy(x)/128;}
"""
    tri.subprocess.run('g++ -std=c++17 -O3 -march=native -fno-math-errno -shared -fPIC -fopenmp -x c++ - -o competition/large.so'.split(),input=s,text=True,check=True)
def run(name,j,seed,count=352,burn=2200,ch=12):
    assert name in ['PM','FM','WCfm']
    lib=ct.CDLL('./competition/large.so')
    lib.fermion.argtypes=fn.argtypes;lib.fermion.restype=None
    lib.testpot.argtypes=[V,D];lib.testpot.restype=D
    p=np.array(load(name+'32')['history'][-1]['p']);p[[39,72,98,99]]*=2
    k=fc.sp.grid@np.linalg.inv(fc.U);X=fc.sp.grid[np.all((k>=-1.e-8)&(k<1-1.e-8),axis=1)]@fc.a
    assert len(X)==128
    mad=[lib.testpot(X.ctypes.data,b) for b in [3.95,4.25,4.65]]
    assert np.max(abs(np.array(mad)+1.1061025867))<1e-8,mad
    t=fc.twists[j];q=(fc.sp.grid+np.array(t)/2)@fc.B;v=q[np.argsort((q*q).sum(1))]
    u=int(p[99]);assert np.linalg.norm(v[u])>np.linalg.norm(v[u-1])+1.e-7
    q=v[:u];h=q[(q[:,0]>1.e-8)|((abs(q[:,0])<1.e-8)&(q[:,1]>0))]
    site=np.ascontiguousarray(np.tile(h,(128//u,1)));assert site.shape==(64,2)
    if name=='WCfm':site=np.ascontiguousarray(X)
    p=np.r_[p,t[1]]
    def ev(x,seed=0):
        x=np.ascontiguousarray(x.reshape(-1,256))
        z=np.empty((len(x),count,263) if seed else (len(x),259))
        lib.fermion(2,128,32,p.ctypes.data,site.ctypes.data,seed,len(x),burn,count,6,.145,x.ctypes.data,z.ctypes.data,None)
        assert np.isfinite(z).all()
        return z
    rng=np.random.default_rng(seed)
    x=rng.random((ch,128,2))@fc.L
    for i in range(1,ch,2):x[i]=rng.permutation(X)+rng.normal(size=X.shape)*.29
    if name=='WCfm':
        for i in range(0,ch,2):x[i]=rng.permutation(X)+rng.normal(size=X.shape)*.44
    v=x[1].copy();y=ev(v)[0]
    for i in range(2):
        a=v.copy();a[0]+=fc.L[i];z=ev(a)[0]
        assert z[2]==y[2]*(-1)**t[i] and abs(z[0]-y[0])<1.e-7
    def fd(h):
        a,b=np.split(ev(np.r_[v.ravel()+h*np.eye(256),v.ravel()-h*np.eye(256)]),2)
        return np.r_[np.trace(a[:,3:]-b[:,3:]),a[:,0]-b[:,0]]/(2*h)
    err=abs((4*fd(.00005)-fd(.0001))/3-np.r_[y[1],y[3:]])
    print('check',name,t,mad,err.max(),flush=True);assert err.max()<.003
    start=time.time();Y=ev(x,seed);s=desc(Y)
    tag='L'+name+str(j);np.save(cache/('race'+tag),Y)
    save(tag,dict(p=p,site=site,seed=seed,spec=[ch,count,burn,6],stats=s,free=(site*site).sum()/128 if name!='WCfm' else None,twist=t,fd=err.max(),mad=mad,seconds=time.time()-start))
    print(tag,s,round(time.time()-start),flush=True)
if __name__=='__main__':
    if len(sys.argv)==1:build()
    else:
        for key in sys.argv[1:]:run(key[:-1],int(key[-1]),204000000+1000*int(key[-1])+100*['PM','FM','WCfm'].index(key[:-1]))
