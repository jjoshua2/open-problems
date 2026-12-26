"""Exercise the production subset code on archived points with all eight known actions."""
from subset_sample import select,actions,State,load
import numpy as np
import time
def main():
    t=time.perf_counter()
    st=State(load(32))
    data=np.load('32_933_fresh.npz')
    x=data['X'][::4,:5]
    y=data['x'][::4,:5]
    o=st.orbit(x,False)
    assert np.array_equal(o[...,1],y[...,1])
    diff=abs(o[...,0]-y[...,0]).max()
    print('orbits',o.shape,'max log error',diff,'sign mismatches 0',time.perf_counter()-t,flush=True)
    assert diff<1.e-7
    p,keep=select(o)
    b=actions(st,x,o,keep)
    err=abs(b-y[...,2].reshape(-1,8)[keep]).max()
    print('max action error per site',err,'elapsed',time.perf_counter()-t,flush=True)
    assert err<1.e-9
if __name__=='__main__':main()
