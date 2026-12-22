"""Time, start and density controls on the high-wavevector contrast."""
from spin import *
def oneblock(key):
    t=readout(key)['twist'];assert np.all(free(t)[q>=3]==1)
    S=structure(bank(key));v=weights().imag
    # Include complementary band through k=9 and the Bragg neighborhood.
    return (S-1)@np.stack([v*(q>=3),v*((q>=3)&(q<3.6)),v*((q>=3.6)&(q<4.2))],1)
def analyze_pair(a,b):
    y=oneblock(a)-oneblock(b)
    out={}
    for name,v in zip(['high','shoulder','bragg'],y.transpose(2,0,1)):
        u,w=np.split(v,2,axis=1)
        out[name]=dict(value=stat(v),start=delta(v[::2]-v[1::2]),time=delta(u-w))
    print(a,b,out,flush=True);return out
if __name__=='__main__':
    out={}
    for seed in [145100000,146100000]:
        out[seed]=analyze_pair('sp3211_'+str(seed+1000),'sp3201_'+str(seed+2000))
    for r in [10,20]:
        seed=157000000+10000*r
        out[seed]=analyze_pair(f'sp{r}11_'+str(seed+1000),f'sp{r}10_'+str(seed))
    save('splits',out)
