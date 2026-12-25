"""joint search with chosen overlaps, from a state that has some of them: python warm.py OUT.pkl '[1,2,3,4]' START.pkl ROUNDS   (START "-" for a cold start; numbers: see overlaps.py)"""
import sys,time,os,math,pickle; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[HERE,os.path.join(HERE,'..','..','search'),os.environ['KAG_ENT']]; from fromnpz import *; from ksearch import *; import overlaps as OV
lattice,P,c,cells,_,cold=R0.NAMES['kagome16']; P=[tuple(p) for p in P]; ov=[]
for k in eval(sys.argv[2]):
    m,R,_=OV.out[k]; R=sorted(R,key=P.index); ov.append((0,0,list(R),{p:OV.ap(m,p) for p in R})); print(k,len(R),R,[OV.ap(m,p) for p in R])
p=Problem(lattices.get(lattice),[(P,c)],overlaps=ov,dt=np.float32); print('placements',p.placements,flush=True); p.start(.1)
d=dict(overlaps=[],X=[]) if sys.argv[3]=='-' else pickle.load(open(sys.argv[3],'rb'))
if d['X']: p.lt=list(d['lt']); p.L=[{q:x.astype(np.float32) for q,x in L.items()} for L in d['L']]
for k,(i,j,R,m) in enumerate(p.overlaps):
    for (i2,j2,r,m2),X in zip(d['overlaps'],d['X']):
        if [tuple(a) for a in r]==[tuple(a) for a in R] and all(tuple(m[a])==tuple(m2[a]) for a in m): p.X[k]={S:np.asarray(x,np.float32) for S,x in X.items()}; print('start for',k)
p.run(1e5,maxit=int(sys.argv[4]),m=6,clip=1e-6,every=1,tol=1e-5,save=sys.argv[1],cold=.015); p.save(sys.argv[1])
