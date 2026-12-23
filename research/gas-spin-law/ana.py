import sys,numpy as np,core,spins as S
def bank(name,tag=''):
    z=np.load(__import__('glob').glob(f'banks/{name}*{tag}.npz')[0]);return z['x'].astype(float),z['l']
def main(name,rep=4,alpha=1.):
    inst=core.instance(name);C=core.cell(inst);n=inst['n_sites'];m=n//2;X,L=bank(name);B,T=X.shape[:2]
    q=S.gvec(C,4.6 if len(C)==2 else 4.4);u,sh=S.shells(q);k=S.kset(C,m);s0=np.concatenate([np.ones(m),-np.ones(m)])
    x=X.reshape(B*T,n,-1);A=S.sk(x,np.tile(s0,(B*T,1)),q);Ch=S.sk(x,None,q)
    P=S.orb(x,k);rng=np.random.default_rng(1);F=np.zeros_like(A)
    for r in range(rep):
        R=np.array([S.resample(P[b],rng.permutation(s0),20*n,alpha,b+10**6*r)[0] for b in range(len(x))]);F+=S.sk(x,R,q)/rep
    ch=lambda a:(a.mean(0),a.reshape(B,T).mean(1).std()/B**.5)
    res=[]
    for a,h in zip(u,sh):
        v=[ch(y[:,h].mean(1)) for y in (Ch,A,F,A-F)];res.append([a,h.sum()]+[float(z) for w in v for z in w])
    res=np.array(res);np.savez(f'out/{name}_sk.npz' if alpha==1. else f'out/{name}_a{alpha:.3f}.npz',res=res)
    print(name,'   q  mult  S_c  S_s(state) S_s(free on same positions) diff')
    for r in res: print('%.3f %2d %.4f(%.4f) %.4f(%.4f) %.4f(%.4f) %+.4f(%.4f)'%tuple(r))
if __name__=='__main__':
    import os;os.makedirs('out',exist_ok=True)
    main(sys.argv[1],*[float(a) if '.' in a else int(a) for a in sys.argv[2:]])
