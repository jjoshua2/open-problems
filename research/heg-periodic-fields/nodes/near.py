"""Check the worst old-subtraction row against standalone finite differences."""
from export import *
from stable import direct
def check():
    item='26_30';g=Gas(26,30)
    p=dict(np.load('nodes/params-26_30.npz'))
    f=portable.make(dict(model='HEG2D',lattice='square',params=dict(rs=30,N_up=13,N_dn=13)))
    i=json.load(open(dest/'stable26_30.json'))['row']
    x=np.load(cache/f'nwalk{item}.npy',mmap_mode='r').reshape(-1,52)[i]
    b=ref(g,x)[0]
    a=direct(g,x,p['node'])[0]
    def log(t):return f(p,30*t)[1]
    err=[]
    for h in [.0005,.00025,.000125]:
        def L(q):return np.array([log(x+q*e) for e in np.eye(52)])
        l,r,u,w=L(-h),L(h),L(-2*h),L(2*h)
        grad=(8*(r-l)-w+u)/(12*h)
        lap=(16*(l+r)-u-w-30*log(x)).sum()/(12*h*h)
        E=1e6/26/30*b[3]-5e5/26/900*(lap+grad@grad)
        err.append([h,E,E-a[0],max(abs(grad-a[6:]))])
    print(i,a[0],err)
    assert max(abs(t[2]) for t in err)<.02
    store('near',dict(sample=i,energy=a[0],fd=err))
if __name__=='__main__':check()
