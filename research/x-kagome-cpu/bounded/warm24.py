import time, numpy as np, pair, kagome_start
t0=time.time()
L=24
# gap
b=pair.kagome(L,L); N=3*L*L; h=np.zeros((N,N))
for i,j,x,y,s,r,dx,dy in b:
    g=(-1)**x if (s,r,dx,dy) in ((2,0,0,1),(0,1,1,-1)) else 1
    if x+dx>=L: g*=1
    if y+dy>=L or y+dy<0: g*=-1
    h[i,j]-=g; h[j,i]-=g
e=np.linalg.eigvalsh(h)
print('gap', e[N//2]-e[N//2-1], flush=True)
c,x=kagome_start.warm(L,L,6,11)
np.save('start24.npy', x)
x2,o,a,xs=c.run(x,pair.HOST,5,8,12,2,0,mode=0)
m,s=pair.mean_se(o[...,0]/c.N)
print('24 Dirac', m, s, 'acc', a.mean(), 'time', time.time()-t0, flush=True)
