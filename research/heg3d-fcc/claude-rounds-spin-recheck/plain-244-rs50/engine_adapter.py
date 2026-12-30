"""Adapter: lets screen.py (unchanged) run on our plain-state kernel (heg.py, libsjb_lu.so) instead of the rounds engine.
run: log|psi|. sample drift=0: plain Metropolis moves of all electrons with spread sqrt(tau). drift=1: one-step Hamiltonian moves with step sqrt(tau), which are drift moves with the exact acceptance test. energy: local energy of the whole system in hartree."""
import os,sys,ctypes,types,numpy as np
Q='/home/claude/q15'; os.environ.setdefault('SJB',Q+'/libsjb_lu.so'); sys.path.insert(0,Q)
import heg,export
class Engine:
    def __init__(s,inst,p,real='double'):
        q=inst['params']; n=(q['N_up'],q['N_dn']); s.g,th,_=export.load(f"{Q}/runs/h{sum(n)}_{int(q['rs'])}.npz",n,float(q['rs'])); par=export.params(s.g,th); s.g.set(th)
        for k,v in p.items(): assert np.allclose(v,par[k],rtol=0,atol=1e-12*max(1,np.abs(v).max())),k   # the published params.npz are these numbers
        s.n=sum(n); s.cell=types.SimpleNamespace(box=np.ones(3)*s.g.L/float(q['rs'])) if False else types.SimpleNamespace(box=np.ones(3)*(4*4*np.pi/3*s.n)**(1/3))
    def run(s,p,x): x=np.ascontiguousarray(x,float); l=np.zeros(len(x)); heg.lib.logs(len(x),heg.P(x),heg.P(l)); return l,None,None,None
    def sample(s,p,x,tau,moves,seed,drift=1):
        x=np.array(x,float,order='C'); seed=int(seed)%(2**40)
        if drift: l,a=s.g.hmc(x,moves,1,float(tau)**.5,seed); return x,l,a
        l=np.zeros(len(x)); a=np.zeros(len(x)); heg.lib.metro(len(x),heg.P(x),heg.P(l),moves,heg.D(float(tau)**.5),0,ctypes.c_uint64(seed),heg.P(a)); return x,l,a.mean()
    def energy(s,p,x): return [s.g.measure(np.ascontiguousarray(x,float))['E']*s.n/1e6]
