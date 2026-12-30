"""Export the three fixed models. Test checkpoint parsing, phase, and order invariance."""
from pilot import *
import pathlib, struct, sys
def export(n):
    bind(n)
    state=pathlib.Path(f'{n}state.dat').read_bytes()
    model=json.loads(pathlib.Path(f'result{n}.json').read_text())
    pc=model['pc']
    x,out=reference(n)
    host=C.CDLL('./host.so')
    host.qmbl_init.argtypes=[C.c_char_p]
    host.logpsi.restype=None
    host.logpsi.argtypes=[ptr,integer,integer,ptr,ptr]
    def run(xx):
        u=np.ascontiguousarray(xx,np.int8)
        a=np.empty(len(xx))
        b=np.empty(len(xx))
        start=time.process_time()
        host.logpsi(u.ctypes.data,len(xx),n,a.ctypes.data,b.ctypes.data)
        return a+1j*b,(time.process_time()-start)/len(xx)
    ix=np.linspace(0,len(x)-1,80,dtype=int)
    for arm in (1,2,3):
        weights=model['models'][str(arm)]['weights']
        path=pathlib.Path(f'host-{n}-{arm}.dat')
        path.write_bytes(state+struct.pack('<i32d',arm,*pc,*weights))
        assert host.qmbl_init(str(path).encode())==0
        y,dt=run(x[ix])
        u,_=run(x[ix[::-1]])
        ratio=act(x[ix],pc,arm,1,431)[:,:27]
        z=ratio@weights/ratio[:,3]
        q=out[ix,0]+np.log(abs(z))+1j*np.pi*(out[ix,1]*np.sign(z)<0)
        error=np.max(abs(np.expm1(q-y)))
        print('HOST',n,arm,'error',error,'cpu per row',dt,flush=True)
        assert np.array_equal(u[::-1],y) and error<1.e-6
if __name__=='__main__': export(int(sys.argv[1]))
