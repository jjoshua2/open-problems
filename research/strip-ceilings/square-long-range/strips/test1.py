"""brute force: lower and upper cluster of 4 x 2 spins (columns -1..2, rows 0, 1 from the seam) in random real parity-even states"""
from lr import *; import sys
torch.manual_seed(int(sys.argv[1]) if len(sys.argv)>1 else 0); R=1; r=2; cols=range(-R,R+2); sites=[(x,a) for x in cols for a in range(r)]; n=len(sites); ix={s:i for i,s in enumerate(sites)}
def rnd(): 
    v=torch.randn(2**n); par=torch.tensor([bin(i).count('1')%2 for i in range(2**n)]); v[par==1]=0; return v/v.norm()
lo,up=rnd(),rnd(); cp=Coupling(R,r); cp.v=torch.randn(len(cp.keys))*.3; phi=torch.tensor(.37)
def op1(v,m,i,N): v=v.reshape(2**i,2,-1); return torch.einsum('ab,xby->xay',m,v.to(m.dtype)).reshape(-1)
def make(psi):
    def ex(req,cp):
        out=[]
        for ops,fl in req:
            ops=dict(ops); v=psi.to(torch.complex128)
            for s in sites:
                m=P[ops[s]] if s in ops else P['I']
                if not (s in ops and ops[s] in 'XZ'):
                    a=torch.as_tensor(angles(cp,fl,s)); m=m@(torch.cos(a)*P['I']+1j*torch.sin(a)*P['Y'])
                v=op1(v,m,ix[s],n)
            out.append(torch.dot(psi.to(torch.complex128),v))
        return out
    return ex
# formula with different states on the two sides: evaluate lower requests in lo and upper ones in up by symmetrising over both assignments
class Two:
    pass
def formula(lo,up):
    # energy() asks the same function for both strips; tag by building it twice
    import lr
    vals={}
    E=0
    req=[];
    fl,fu=make(lo),make(up)
    src=lr.energy.__code__
    def expect(rq,cp): return [ (fl([q],cp)[0],fu([q],cp)[0]) for q in rq]
    # copy of the final sum
    class Pair: pass
    store={}
    def ex(rq,cp):
        a,b=fl(rq,cp),fu(rq,cp); store['a'],store['b']=a,b; return [torch.tensor(0j)]*len(rq)
    return ex,store
# direct
N=2*n; psi=torch.kron(lo,up).to(torch.complex128); 
def two(v,m1,i,m2,j): return op1(op1(v,m1,i,N),m2,j,N)
for i in sites:
    for j in sites:
        J=cp.J(i,j)
        if J is not None: psi=torch.cos(J)*psi-1j*torch.sin(J)*two(psi,P['Y'],ix[i],P['Y'],n+ix[j])
for x in cols: k=phi*s_(x,0); psi=torch.cos(k)*psi+1j*torch.sin(k)*two(psi,P['X'],ix[x,0],P['X'],n+ix[x,0])
print('norm',float(psi.norm()),'imaginary part',float(psi.imag.abs().max()))
def expv(h,L,U):
    idx=[ix[s] for s in L]+[n+ix[s] for s in U]; k=len(idx); t=psi.reshape([2]*N); rest=[q for q in range(N) if q not in idx]; m=t.permute(idx+rest).reshape(2**k,-1); return float(torch.einsum('ax,ab,bx->',m.conj(),h,m).real)
direct={name:w*expv(h,L,U) for name,L,U,h,w in terms(r-1)}
import lr
def both(req,cp): return req
# evaluate the plan with distinct states: monkeypatch by running energy with an expect that returns indices
class V(list): pass
def energy2():
    fl,fu=make(lo),make(up); cache={}
    parts={}
    req_store={}
    def ex(rq,cp): req_store['r']=rq; return [torch.tensor(1.+0j)]*len(rq)
    # re-run the loop of lr.energy but with separate values
    import inspect, textwrap
    src=inspect.getsource(lr.energy).replace('v=expect(req,cp)','va,vb=expect(req,cp)').replace('v[a]*v[b]','va[a]*vb[b]'); ns=dict(lr.__dict__); exec(src,ns)
    p={}; ns['energy'](lambda rq,cp:(fl(rq,cp),fu(rq,cp)),cp,phi,r-1,p); return p
p=energy2()
for k in direct: print(k,'direct %.12f formula %.12f'%(direct[k],float(p[k])))
