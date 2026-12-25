import sys; H=int(sys.argv[1]); ms=list(map(int,sys.argv[2:])); sys.path.insert(0,'/home/user/kag'); sys.argv=['x','4','96','1','o']
import su2k; from su2k import *; from link import *; lat=SSL(H); n=lat.n; F=strip_model(lat,.68); t=time.time(); S=su2.Strip(n,su2.Mpo(n,terms(F)),seed_dims(n,0),seed=1); grow(S,20,8,2)
for m in ms:
    grow(S,m,0); [S.sweep() for _ in range(4)]; print(H,m,'%.7f'%(S.energy()/n),S.size(),S.D[n-1],f'{time.time()-t:.0f}s',flush=True); pickle.dump((S,F,None),open(f'C{H}_{m}.pkl','wb'))
