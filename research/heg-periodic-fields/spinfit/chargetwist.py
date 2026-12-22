"""Estimate the diagonal pair measure g_c for subsequent spin contrast prediction."""
from law import *
def make(r,seed,nt):
    charges=[]
    c=ct.CDLL('./spinfit/charge.so')
    c.spinwaves.argtypes=libf.spinwaves.argtypes;c.spinwaves.restype=None
    for j,t in enumerate([[1,0],[1,1],[0,1]][:nt]):
        key='sp'+str(r)+str(t[0])+str(t[1])+'_'+str(seed+1000*j)
        x=bank(key)[:,::3,7:].reshape(-1,120,2);a=np.ascontiguousarray(x@B.T)
        z=np.empty((len(x),len(g)));lim=int(abs(g).max())
        c.spinwaves(len(x),120,len(g),lim,g.ctypes.data,a.ctypes.data,z.ctypes.data)
        assert abs(z[0]-abs(np.exp(1j*x[0]@k.T).sum(0))**2/120).max()<1.e-10
        charges.append(z.mean(0))
    np.save(cache/('rhoC'+str(seed)),np.mean(charges,0))
    print(r,seed,flush=True)
if __name__=='__main__':
    for spec in [(32,145100000,3),(10,157100000,2),(20,157200000,2)]:make(*spec)
