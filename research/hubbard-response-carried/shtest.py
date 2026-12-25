"""anchor energy (determinant alone, numbers of a run) on 8x48 for several fillings"""
import sys, time, numpy as np, hubbf as H, pbf, cells as J
run=sys.argv[1]; ref=J.Ref(8); q=np.load("shell.npz")["q"]
S={"live":((0,348),(372,376)),"380":((0,348),(380,384)),"384":((0,348),(384,388)),"rm342+348":((0,342),(346,356)),"rm338+348":((0,338),(342,356)),"half shell":None}
if len(sys.argv)>2: S={k:S[k] for k in sys.argv[2].split(",")}
for nm,f in S.items():
    J.FILL[8,48,176]=f or ((0,348),(372,376)); c=J.Cell(ref,8,48,176)
    if f is None:
        J.FILL[8,48,176]=((0,348),(348,352)); a=J.Cell(ref,8,48,176).Phi0   # any four; replaced below
        J.FILL[8,48,178]=((0,356),); b=J.Cell(ref,8,48,178); import mf; l=c.g.lat; L=l.L; A=mf.hmf(l,J.MF0,8,-0.5); hu,hd=A[:L,:L],-A[L:,L:]; hm=np.diag(np.diag(hu-hd)/2); e,v=np.linalg.eigh(np.block([[(hu+hd)/2,hm],[hm,(hu+hd)/2]])); X=pbf.expA(pbf.hop(l),J.TAU/2); c.Phi0=np.linalg.qr(np.kron(np.eye(2),X)@np.hstack([v[:,:348],v[:,348:356]@q]))[0]
    st=J.build(c,run); t=time.time(); r=H.seeds(128,5); x=H.random_conf(st.geo.lat,128,*st.N,5); st.run(x,r,seeded=False,burn=250,single=True,eloc=False); o=st.run(x,r,ns=24,thin=4,single=True); E=np.asarray(o[1]).reshape(24,128)/384; m=E.mean(0); print(f"{nm:12s} {E.mean():.5f} +- {m.std(ddof=1)/128**.5:.5f} halves {E[12:].mean()-E[:12].mean():+.5f} t {time.time()-t:.0f}",flush=True)
