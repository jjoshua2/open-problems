from check_two import *
import ctypes as ct
z=np.load('runs.npz');X=z['32_735_x_X'][4,5:9]
d=load(32)
Y=np.concatenate([parse(connected(x,d)[0]) for x in X])
for kind in ['32','two-shift']:
 f=build(kind)
 def env(func):
    return dict(zip(func.__code__.co_freevars,[c.cell_contents for c in func.__closure__]))
 q=env(f)
 if kind=='32': L=q['lib']; hosts=[q['h']]
 else: L=env(q['one'])['lib']; hosts=q['hosts']
 def counts():
    z=np.zeros((len(hosts),3),np.int64)
    for i,h in enumerate(hosts):L.host_stats(h,z[i].ctypes.data_as(ct.c_void_p))
    return z
 for n in (64,920,len(Y)):
    a=counts(); t=time.time();cpu=time.process_time()
    out=f(Y[:n])
    print(kind,n,'cpu',time.process_time()-cpu,'wall',time.time()-t,'rebuild/step/near',counts()-a, flush=True)
