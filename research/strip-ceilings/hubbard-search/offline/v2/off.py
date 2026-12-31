"""offline: gates and couplings from a half-chain state. off.py in.pkl out.pkl plan(DxNxPxK,..) cycles fitsteps"""
import sys; sys.path.insert(0,'/home/user/hub')
from seam import *
import fb2 as old
torch=old.torch
class Seam3(old.Seams2):
    def feed(S,R): S.R={c:torch.tensor(R[c][0]) for c in S.need}; S.err=max(e for _,e in R.values()); return S
def sym_strings(T,W=8):
    """row-zero strings: average of row zero and of the mirror image of row three"""
    from conv import strings_of
    a=strings_of(T); b={}
    for sites,co in T:
        if max(sites)<3*W or min(sites)<2*W: continue
        n=len(sites); O=sum(c*PATHMAT(p) for p,c in co.items()) if n<=2 else None
    return a
def evaluate(s,th,steps,verbose=True):
    """total energy per site after refitting the gates; new gates; effective terms"""
    t=time.time(); P=Proof(s.A,s.C,s.N,s.W); er,x=P.rows(); R=densities(P); S=Seam3().feed(R); t1=time.time()-t; e0=float(S.energy([old.gate4(torch.tensor(a)) for a in th])); th=old.fit(S,torch.tensor(th),steps) if steps else torch.tensor(th); G=[old.gate4(a) for a in th]; e1=float(S.energy(G))
    return dict(E0=(er+e0)/32,E=(er+e1)/32,rows=er,seam=e1,err=(x,S.err),th=th.numpy(),S=S,G=G,t=(t1,time.time()-t))
if __name__=='__main__':
    f=sys.argv[1]; d=pickle.load(open(f,'rb')); Q,w,l=build(8,d['strings'],cut=.03); s=Half(Q,8,28); s.start(d['A'],d['C']); s.middle(30); z=evaluate(s,d['th'],int(sys.argv[2])); print({k:v for k,v in z.items() if k in ('E0','E','rows','seam','err','t')})
