import numpy as np, itertools
rs=10.0
V=36*4*np.pi/3*rs**3; a=(V/18)**(1/3); Ls=np.array([3*a,3*a,2*a])
ks=[]
for n in itertools.product(range(-4,5),repeat=3):
    G=2*np.pi*np.array(n)/Ls; ks.append((round(float(G@G),9),n))
ks.sort()
for k2,n in ks[:24]: print(k2,n)
