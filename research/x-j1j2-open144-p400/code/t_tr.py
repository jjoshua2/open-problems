import numpy as np, transfer, fit, pair, cells, time
z=np.load('/workspace/x_j1j2_sq144/runs256_05/fit256_05b.npz')
fb=fit.bcs(20,20)
f=transfer.transfer(z['f'],16,20,fb)
# self check 16 -> 16
f16=transfer.transfer(z['f'],16,16,z['f'])
print('self', np.abs(f16-z['f']).max())
L,M,b,J=cells.cell('sq-20x20-0.5'); N=400
for name, ff in (('transfer', f), ('bcs', fb)):
    c=pair.Cell(N,b,J,ff); t=time.time(); x=c.start(16,1); x,o,a,xs=c.run(x,pair.HOST,3,40,30,2,0,mode=0)
    m,se=pair.mean_se(o[...,0]); print(name, 'E/N %.6f(%.6f)'%(m/N,se/N), 'var/N %.4f'%(o[...,0].var()/N), 't %.1f'%(time.time()-t))
np.savez('/workspace/x_j1j2_open144_p400/runs/init400.npz', f=f, fb=fb)
