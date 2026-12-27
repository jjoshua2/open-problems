import numpy as np, pair
for L in (8,10,16,20):
  for ax in (1,-1):
    for ay in (1,-1):
      b=pair.kagome(L,L); N=3*L*L; h=np.zeros((N,N))
      for i,j,x,y,s,r,dx,dy in b:
        g=(-1)**x if (s,r,dx,dy) in ((2,0,0,1),(0,1,1,-1)) else 1
        if x+dx>=L: g*=ax
        if y+dy>=L or y+dy<0: g*=ay
        h[i,j]-=g; h[j,i]-=g
      e=np.linalg.eigvalsh(h)
      print(L, ax, ay, 'gap', e[N//2]-e[N//2-1], 'E_Fermi', e[N//2-1])
