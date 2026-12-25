"""old 32-site states -> left half, effective strings of row zero (mirror-averaged), gates"""
import sys; sys.path.insert(0,'/home/user/hub')
import fb2 as old, pickle, numpy as np
from half import *
def left_tensors(st):
    ch=old.Chain(st); return [ {q:v for q,v in a.items()} for a in ch.A[:16]]
def strings_of(terms,W=8):
    out={}
    for sites,co in terms:
        if min(sites)>=W or max(sites)>=2*W: continue
        for p,c in co.items():
            if abs(c)>1e-9: key=tuple((s,a,K) for s,(a,K) in zip(sites,p)); out[key]=out.get(key,0.)+c
    return out
def effective(f):
    """terms with the gates and densities stored in f"""
    d=pickle.load(open(f,'rb')); s=old.load(f); m=old.copy_state(s,old.Mpo(32,old.bare(s.hop,8.,32))); S=old.Seams2().measure(m); G=[old.gate4(old.torch.tensor(t)) for t in d['th']]
    e,ops=S.effective(G); return d,m,S,e,ops,old.terms_of(s.hop,ops)
if __name__=='__main__':
    f,out=sys.argv[1:3]; d,m,S,e,ops,T=effective(f); A=left_tensors(m); C={}
    rng=np.random.default_rng(0); D={r:v.shape[1] for (l,r),v in A[-1].items()}
    C={r:rng.normal(size=(x,D[28-r[0],r[1]])) for r,x in D.items() if (28-r[0],r[1]) in D}; A[-1]={q:v for q,v in A[-1].items() if q[1] in C}
    pickle.dump(dict(A=A,C=C,strings=strings_of(T),th=d['th'],seam=e,E=d.get('E')),open(out,'wb')); print('saved',f,'seam energy',e,'strings',len(strings_of(T)))
