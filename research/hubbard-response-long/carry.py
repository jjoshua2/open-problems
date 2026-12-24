"""Add to a state what training together with the response changed in another, smaller cell: carry.py big.npz before.npz after.npz scale out.npz
Tables of the same stripe period only; orbitals stay. Writes the new state without a response, and the carried coefficients to out_coef.npy"""
import sys,numpy as np,pbf,start
b,db=pbf.load(sys.argv[1]); s0,_=pbf.load(sys.argv[2]); s1,d1=pbf.load(sys.argv[3]); f=float(sys.argv[4]); g,g0=b.geo,s1.geo; assert g.lam==g0.lam and g.rh==g0.rh and g.rb==g0.rb; l=g.lat
src=(l.x%2)*g0.ly+(l.y%(2*g.lam)); assert g0.ly%(2*g.lam)==0
def slots(r,skip):
    a,c=pbf.disp(g.lx,g.ly,r)[skip:],pbf.disp(g0.lx,g0.ly,r)[skip:]; sg=lambda v,n: v if 2*v<=n else v-n; m=np.array([c.index((sg(p,g.lx)%g0.lx,sg(q,g.ly)%g0.ly)) for p,q in a]); return m,1.0/np.bincount(m)[m]
k={q:getattr(b,q).copy() for q in b.KEYS}; sg=g.stag*np.take(g0.stag,src); n={}
for q in ("B","h0","h","t0","t","e0","e"):
    D=getattr(s1,q)-getattr(s0,q); ax=1 if q[0] in "Bhe" else 0; D=np.take(D,src,axis=ax)
    if q=="e0": D=D*sg[None,:,None]
    if q=="e": D=D*sg[None,:,None,None,None]
    if q=="B": m,c=slots(g0.rb,0); D=D[:,:,m]*c[:,None,None]
    if q in("h","e"): m,c=slots(g0.rh,1); D=D[:,:,m]*c[:,None,None]
    if q=="t": m,c=slots(g0.rh,1); D=D[:,m]*c[:,None,None]
    n[q]=(abs(D).max(),abs(k[q]).max()); k[q]=k[q]+f*D
for q in "wuv": D=start.pair_by_distance(l,getattr(s1,q)-getattr(s0,q),g0.lat); n[q]=(abs(D).max(),abs(k[q]).max()); k[q]=k[q]+f*D
print({q:tuple(np.round(v,3)) for q,v in n.items()}); a=pbf.PState(g,*b.N,b.Phi,b.U,**k); a.save(sys.argv[5],x=db['x'])
if 'coef' in d1: np.save(sys.argv[5].replace('.npz','_coef.npy'),d1['coef'])
