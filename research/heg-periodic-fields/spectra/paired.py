"""Check held-out endpoint comparisons by evaluating both local energies on each side."""
from validate import *
def run(n):
    id='S'+str(n);m,p,q=prepare(id,'P25');lib=ct.CDLL('./spectra/extrasquare.so')
    lib.sample.argtypes=m.lib.sample.argtypes;lib.sample.restype=None;m.lib=lib
    q=np.array(readout('extended'+id)['params'])
    a=bank('direct'+id)[8:,::2];b=bank('extended'+id)[:,::2]
    out=compare2(m,p,q,a,b)
    print(id,out['vsAlt'],out['overlap'],flush=True);save('bridge'+id,out)
if __name__=='__main__':
    for n in [114,74]:run(n)
