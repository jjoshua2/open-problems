from u1seam import *
f,W,git=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); H,th,V=pickle.load(open(f,'rb')); src=open('loop.py').read(); exec(src[src.index('def widen'):src.index('if a.init')]); H=widen(H,V); S=None; t=time.time()
for m in map(int,sys.argv[4:]):
    S=optimise(W,tolist(H),[(m,7 if m<600 else 5)],S=S,log=lambda *a:0) if S is None else optimise(W,S.HL,[(m,7 if m<600 else 5)],S=S,log=lambda *a:0) if 0 else (lambda: (S.expand(m),[S.sweep() for _ in range(6)],S)[-1])()
    t1=time.time()-t; st=St(S); O=rdms(st); print(m,sum(S.dims(3).values()),f'{S.energy():.6f}',f'{total(st,gates(th),O):.6f}','fp',st.k,f't={t1:.0f} {time.time()-t:.0f}',flush=True)
if git: G,th=optimise_gates(O,MS,th,iters=git); print('refit',total(st,G,O),time.time()-t); pickle.dump((H,th,W),open(sys.argv[1]+'.ref','wb'))
