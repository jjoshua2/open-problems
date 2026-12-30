import numpy as np,heg
np.set_printoptions(precision=3,linewidth=200,suppress=True)
z=np.load('runs/a114_10.npz'); g=heg.Gas(114,10.); g.set(z['th']); print(z['hist'][:,0][:40]); m=g.measure(z['X']); E=m['E']; i=np.argsort(-abs(E-np.median(E)))[:6]; print(np.median(E),np.std(np.sort(E)[6:-6])); print(E[i],m['V'][i],m['Kl'][i],m['Kg'][i],m['lp'][i],m['lp'].mean())
for a in ('up','ua','pc','ps','T','ep','ea'): print(a,z['th'][g.lab==a])
x=z['X'][i[0]]; r=x.reshape(-1,3); d=r[:,None]-r; d-=g.L*np.round(d/g.L); D=np.sqrt((d**2).sum(-1))+1e9*np.eye(114); print('min r',D.min(),np.unravel_index(D.argmin(),D.shape))
