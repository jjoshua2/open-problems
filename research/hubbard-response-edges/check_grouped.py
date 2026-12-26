"""Test two 6x32 hosts on the identical layout of the original 16-parent audit.
Also instrument rebuild counts, with both splits and larger batches."""
from check_two import build,parse,connected
from sampler import load,State
from edges import signed
import ctypes as ct
import numpy as np
import time
def counter(f):
    def variables(g):
        return dict(zip(g.__code__.co_freevars,[c.cell_contents for c in g.__closure__]))
    q=variables(f)
    if 'one' in q:
        hosts=q['hosts']; lib=variables(q['one'])['lib']
    else:
        hosts=[q['h']]; lib=q['lib']
    def get():
        z=np.zeros((len(hosts),3),np.int64)
        for i,h in enumerate(hosts):
            lib.host_stats(h,z[i].ctypes.data_as(ct.c_void_p))
        return z
    return get

def main():
    z=np.load('runs.npz');a=np.load('translations.npz')
    X=np.concatenate([z[f'32_{seed}_x_X'][::8,:2].reshape(-1,192) for seed in (735,791)])
    o=np.concatenate([a[f'32_{seed}'][::8,:2].reshape(-1,8,3) for seed in (735,791)])
    d=load(32)
    blocks=[(parse(y),h) for y,h in (connected(x,d) for x in X)]
    # A single batch comparing two common bad sizes and four full connected blocks.
    demo=np.concatenate([parse(connected(x,d)[0]) for x in z['32_735_x_X'][4,5:9]])
    st=State(d)
    for label,count in [('grouped-single',1),('grouped-two',2)]:
        f=build(label)
        get=counter(f)
        l,s,e,_=signed(o[:,:count])
        amp=f(parse(X))
        err=np.max(abs(amp.real-l))
        assert err<1.e-7 and np.all(s==np.sign(np.cos(amp.imag)))
        print(label,'input',err,flush=True)
        for n in [64,920,1830]:
            b=get(); start=time.process_time(); u=f(demo[:n]); duration=time.process_time()-start
            stats=get()-b
            print(label,n,'cpu',duration,'full,step,near',stats.tolist(),flush=True)
            assert np.all(stats[:,0]<=8)
            if n==920:
                # Independently recompute new determinants for individual neighbors.
                sample=np.unique(np.r_[0,1,16,63,70,225,229,230,459,460,461,690,895,919])
                y=demo[sample,192:]+2*demo[sample,:192]
                exact=np.stack([st.shift(y,k,False) for k in range(count)],axis=1)
                el,sg,_,_=signed(exact)
                diff=abs(u[sample].real-el).max()
                print(label,'fresh neighbor check',len(y),diff,flush=True)
                assert diff<1.e-7 and np.all(np.sign(np.cos(u[sample].imag))==sg)
        errors=[];durations=[]
        for rep in range(3):
            before=get();start=time.process_time()
            for i,(y,h) in enumerate(blocks):
                a1=f(y)
                E=h@np.exp(a1-a1[0])/192
                errors.append(abs(e[i]-E))
            durations.append(time.process_time()-start)
            print(label,'rep',rep,'counts',(get()-before).tolist(),'CPU',durations[-1],
                  'max E err',max(errors),flush=True)
            assert max(errors)<1.e-7
        print(label,'median',np.median(durations),flush=True)
if __name__=='__main__':main()
