import numpy as np, glob
for tag,b,c,s in (('star',177,12,2),('star',220,15,2),('star',29,7,2),('pr52',274,0,1)):
    print(tag,b,c,s)
    for bb in (b-1,b,b+1):
        z=np.load(f'blocks_{tag}/block_{bb:04d}.npz'); g=z['eloc']-z['kgrad']
        print('  block',bb,'chain',c,'gap',np.round(g[c],0).tolist(),'eloc',np.round(z['eloc'][c],0).tolist(),'logpsi',np.round(z['logpsi'][c],2).tolist())
    z=np.load(f'blocks_{tag}/block_{b:04d}.npz')
    x=z['x'][c]
    for k in range(3):
        print('   |x[k+1]-x[k]|', float(np.abs(x[k+1]-x[k]).max()))
