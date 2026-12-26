"""Does the same grouped kernel preserve the eight-position 6x16 state?"""
from check_grouped import counter
from check_two import build,connected,load,parse
from edges import signed
from pathlib import Path
import numpy as np,time

def transfer():
    dst=Path('grouped-eight16')
    dst.mkdir(exist_ok=True)
    for f in ('fast_host.cpp','host_state.py','state.npz'):
        data=(Path('grouped-two' if f=='fast_host.cpp' else '16')/f).read_bytes()
        if (dst/f).exists() and (dst/f).read_bytes()!=data:raise FileExistsError(f)
        if not (dst/f).exists():(dst/f).write_bytes(data)
    z=np.load('runs.npz')
    X=z['16_735_x_X'][4,5:9]
    O=z['16_735_o'][4,5:9]
    l,s,e,_=signed(O)
    f=build('grouped-eight16')
    get=counter(f)
    d=load(16)
    q=f(parse(X))
    assert abs(l-q.real).max()<1e-8 and np.all(s==np.sign(np.cos(q.imag)))
    blocks=[connected(x,d) for x in X]
    Y=parse(np.concatenate([y for y,h in blocks]))
    before=get()
    start=time.process_time()
    a=f(Y)
    print('rows',len(a),'cpu',time.process_time()-start,'counts', (get()-before).tolist())
    i=0
    for j,(y,h) in enumerate(blocks):
        u=a[i:i+len(y)]
        E=h@np.exp(u-u[0])/96
        print('parent',j,'E',E.real,'error',abs(E-e[j]))
        assert abs(E-e[j])<1e-8
        i+=len(y)
if __name__=='__main__':transfer()
