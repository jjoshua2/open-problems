"""python make_run.py RUN.py MODEL.pkl GATES.pkl OUT.py: copies run.py with new edge couplings (edge_model) and new gates (GATE_F, GATE_G).  The columns of G are
stored in the basis that RUN.py has already (GATE_V), as reflections (reflections.py)"""
import sys,os,pickle,importlib.util
sys.path[:0]=[os.path.dirname(os.path.abspath(__file__)),os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')]
import numpy as np
from strip import Model
from coder import text
from reflections import columns
SF,D0=15,1e-4         # f in units of 2^-15; the step of a column of G is D0 / sqrt(weight + 1e-5)
def model_text(q):
    ref=Model(q.W); L=['def edge_model(W):','    """Strip Hamiltonian whose ground state is used as the trial state (guessed, no accuracy needed)."""','    m=Model(W); A=np.array']; fm=lambda M: np.array2string(np.round(np.asarray(M,float),7)+0.,separator=',',max_line_width=10**6,threshold=10**6).replace(' ','')
    for n in 'hvd':
        for y in range(q.W):
            x,r=getattr(q,n)[y],getattr(ref,n)[y]
            if x is not None and not np.allclose(x,r,atol=1e-9): L.append('    m.%s[%d]=A(%s)'%(n,y,fm(x)))
    for y in range(q.W):
        if np.any(q.f[y]): L.append('    m.f[%d]=A(%s)'%(y,fm(q.f[y])))
    for r,d1,d2,T in q.tri: L.append('    m.tri.append([%d,%d,%d,A(%s)])'%(r,d1,d2,fm(T)))
    return '\n'.join(L+['    return m\n'])
if __name__=='__main__':
    s=open(sys.argv[1]).read(); q=pickle.load(open(sys.argv[2],'rb')); q=q[0] if isinstance(q,(tuple,list)) else q; f,G=[np.asarray(x) for x in pickle.load(open(sys.argv[3],'rb'))]
    sp=importlib.util.spec_from_file_location('entry',sys.argv[1]); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m); v=m.numbers(m.GATE_V); V,o=m.gate_basis(v); p=np.kron(v[512:528]/2.0**20,v[528:]/2.0**20)[o]
    ints=np.concatenate(columns((G@V)[:,o],D0/np.sqrt(p+1e-5))); print('G off by %.1e, weighted'%float((((m.large_gate(ints,V,o)-G)@V[:,o])**2*p).sum()**.5))
    a=s.index('def edge_model(W):'); b=s.index('# ---------- gates, in units'); s=s[:a]+model_text(q)+s[b:]
    for name,x in (('GATE_F',np.rint(f*2**SF).astype(int).ravel()),('GATE_G',ints)): a=s.index('\n'+name+'="""\n')+len(name)+6; b=s.index('"""',a); s=s[:a]+text(x)+s[b:]
    open(sys.argv[4],'w').write(s); print(len(s),'bytes')
