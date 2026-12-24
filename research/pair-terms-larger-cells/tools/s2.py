"""total spin <S^2> of a state from walkers: python s2.py TRAINING.npz [walkers] ; S^2 = Sz(Sz+1) + N_dn - sum over up-down pairs of psi(places swapped)/psi. Swaps that keep the
antisymmetry of like spins make this exact for a state antisymmetric in each spin species."""
import sys,json,time,os;sys.path.insert(0,'/home/user/pm4/train');import numpy as np
from model import make_cfg
from cpsi import Psi
z=dict(np.load(sys.argv[1],allow_pickle=True));c=make_cfg(**json.loads(str(z['cfg'])));p={k[2:]:v for k,v in z.items() if k.startswith('p_')}
nw=int(sys.argv[2]) if len(sys.argv)>2 else 256;x=np.array(z['x'][:nw],float).reshape(-1,c.n,2);f=Psi(c,p,int(os.environ.get('NT','4')))
nd=c.n-c.nup;sz=(c.nup-nd)/2;S=[];t=time.time()
for a in x:
    y=np.repeat(a[None],1+c.nup*nd,0);q=1
    for i in range(c.nup):
        for j in range(c.nup,c.n):y[q,[i,j]]=a[[j,i]];q+=1
    s,l=f(y.reshape(len(y),-1));S.append(sz*(sz+1)+nd-(s[1:]*s[0]*np.exp(l[1:]-l[0])).sum())
S=np.array(S);b=S[:len(S)//16*16].reshape(16,-1).mean(1)
print(sys.argv[1],'S2 %.2f +- %.2f'%(S.mean(),S.std()/len(S)**.5),'median %.2f'%np.median(S),'blocks +- %.2f'%(b.std()/15**.5),'walkers',len(S),'t %.0f'%(time.time()-t))
