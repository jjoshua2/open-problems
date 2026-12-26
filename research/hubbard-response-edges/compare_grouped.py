"""Compare every output of a fixed 920-row connected batch in one process."""
import numpy as np,time,os
from check_grouped import build,counter,load,connected,parse
z=np.load('runs.npz');d=load(32)
Y=np.concatenate([parse(connected(x,d)[0]) for x in z['32_735_x_X'][4,5:7]])
assert len(Y)==920
out=[]
for label,cache in [('two-shift','16'),('grouped-two','grouped-two')]:
    os.environ['QMBL_BUILD_DIR']=os.path.abspath(cache)
    f=build(label)
    _=f(Y[:64])
    get=counter(f)
    before=get();t=time.process_time()
    out.append(f(Y))
    print(label,len(Y),time.process_time()-t,(get()-before).tolist(),flush=True)
dif=out[0]-out[1]
print('max log',abs(dif.real).max(),'phase',abs(np.angle(np.exp(1j*dif.imag))).max(),flush=True)
assert np.isfinite(dif).all() and abs(dif).max()<1.e-7
