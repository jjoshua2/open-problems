"""Slow reference amplitude on nonsingular inputs, for research comparisons.
All local energies are computed via all connected configurations. No random edge
enters this state. Run from the study directory with the checked inputs present.
"""
from pathlib import Path
from hashlib import sha256
import numpy as np
from fetch import ENTRIES
from sampler import State
from edges import signed

def make(params_path,alpha):
    digest=sha256(Path(params_path).read_bytes()).hexdigest()
    ly=next((ly for ly,(_,_,f) in ENTRIES.items() if digest==f['state.npz']),None)
    if ly is None: raise ValueError('Use the frozen 6x16 or 6x32 checkpoint')
    with np.load(params_path) as d:
        st=State({k:d[k] for k in d})
    E0={16:-.760047,32:-.758635}[ly]
    def logpsi(bits):
        x=np.asarray(bits)
        if x.ndim!=2 or x.shape[1]!=2*st.L or not np.all((x==0)|(x==1)):
            raise ValueError('expected an occupation batch, down first')
        X=(x[:,st.L:]+2*x[:,:st.L]).astype(np.int8)
        out=[]
        for i in range(0,len(x),32):
            y=X[i:i+32]
            o=st.orbit(y) if ly==16 else st.val(y)[:,None,:]
            l,s,e,w=signed(o)
            a=np.log1p(-alpha*np.tanh((e-E0)*st.L/1.5))
            out.append(l+a+1j*np.where(s<0,np.pi,0.))
        return np.concatenate(out) if out else np.empty(0,complex)
    return logpsi

def build(params_path): return make(params_path,.06)
def larger(params_path): return make(params_path,.12)

def conservative(params_path):
    with np.load(params_path) as d:
        # Width <= 8N + 8N/2 on these square lattices. Rounded down safe step.
        a=1.5/(12*int(d['N'])+1.5)
    return make(params_path,a)

if __name__=='__main__':
    for ly in (16,32):
        f=build(f'{ly}/state.npz')
        x=np.load(f'{ly}_735_x.npz')['X'][0,:8]
        o=np.load(f'{ly}_735.npz')['o'][0,:8]
        l,s,e,_=signed(o)
        q=f(np.column_stack((x>>1,x&1)))
        assert (np.sign(np.cos(q.imag))==s).all()
        assert np.max(abs(np.exp(q.real-l)-(1-.06*np.tanh((e+{16:.760047,32:.758635}[ly])*6*ly/1.5))))<1.e-9
        print(ly,'corrected amplitudes OK')
