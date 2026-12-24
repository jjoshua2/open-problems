import cell128 as c
from cell128 import *
for name in ['PM','stripe']:
  for j in [0,1]:
    m=Cell128(name,32,j)
    rng=np.random.default_rng(3); x=rng.permutation(m.X)+rng.normal(size=(128,2))*.3
    z=m.call(m.p,x)[0][0]
    t=fc.twists[j]
    msg=[]
    for i in range(2):
        a=x.copy(); a[0]+=fc.L[i]; zz=m.call(m.p,a)[0][0]
        msg.append((zz[2]==z[2]*(-1)**t[i], abs(zz[0]-z[0])))
    # fd check
    h=5e-5; dx=h*np.eye(256)
    A,B=np.split(m.call(m.p,np.r_[x.ravel()+dx,x.ravel()-dx])[0],2)
    fd=np.r_[np.trace(A[:,3:]-B[:,3:]),A[:,0]-B[:,0]]/(2*h)
    err=abs(fd-np.r_[z[1],z[3:]]).max()
    print(name,j,'E',z[:7],'sign',z[2],'periodic',msg,'fd',err)
    if name=='PM':
        p=np.array(load('LPM'+str(j))['p']); print(' pmatch', abs(p-m.p[:101]).max(), 'LPM E', load('LPM'+str(j))['stats']['E'])
