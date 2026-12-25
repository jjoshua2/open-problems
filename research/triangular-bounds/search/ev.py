from gates import *; import sys,pickle,time
W,m,git=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]); Ms=dict(h=rot(1),v=rot(-1),d=rot(-1)); mod,th=pickle.load(open(sys.argv[4],'rb')); iu=torch.triu_indices(16,16,1)
if W!=mod.W: 
    src=open('aloop.py').read(); exec(src[src.index('def widen'):src.index('mod=widen')]); mod=widen(mod,W)
t=time.time(); plan=[(32,8),(64,8),(128,6),(256,5),(512,5)]; plan=[p for p in plan if p[0]<m]+[(m,8)]
S=optimise(mod,plan); st=State(S.AL,S.C[-1]); O=rdms(st,Ms); G=[]
for x in th: K=torch.zeros(16,16,dtype=T64).index_put((iu[0],iu[1]),x.double()); G.append(torch.linalg.matrix_exp(K-K.T))
b,s=total(st,G,Ms,O); print(W,m,'energy',(2*b+s)/2/W,time.time()-t,flush=True)
if git: G,th=optimise_gates(O,Ms,th,iters=git); b,s=total(st,G,Ms,O); print('gates refit',(2*b+s)/2/W); pickle.dump((mod,th),open(sys.argv[5],'wb'))
