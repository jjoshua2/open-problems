from common import *
lib=ct.CDLL('./exchange/angular.so')
lib.angular.argtypes=[I,I,I,I,V,V];lib.angular.restype=None
def calc(x,d,n,tri):
    assert 0<n<=128 and n%2==0 and (tri and n==64 and d==2 or not tri and (d==3 and n>=54 or d==2 and n>=12))
    x=np.ascontiguousarray(x.reshape(-1,d*n),float)
    y=np.empty((len(x),50,1+d*n))
    lib.angular(d,n,int(tri),len(x),x.ctypes.data,y.ctypes.data)
    return y
def info(tag):
    y=np.load(cache/(tag+'.npy'),mmap_mode='r')
    d=3 if y.shape[2]==169 else 2;n=(y.shape[2]-7)//d
    r=int(tag[6:]) if tag.startswith('follow') else int(tag.split('_')[-1]) if '_' in tag else 30
    return y,d,n,n==64,r
def measure(tag):
    y,d,n,tri,r=info(tag)
    x=y[:,:,7:].reshape(-1,n*d)
    K=5e5/n/r**2;v=[];Q=[];F=[]
    for i in range(0,len(x),192):
        z=calc(x[i:i+192],d,n,tri);g=z[:,:,1:]
        v.append(z[:,:,0].copy());Q.append((K*(g@g.transpose(0,2,1))).astype('f'))
    f=np.vstack(v);q=np.vstack(Q)
    e=y[:,:,5].copy()
    np.savez(cache/('triple'+tag),E=e,F=f,Q=q,d=d,r=r,n=n)
    print(tag,e.mean().round(3),np.round(np.std(f,0)[::10],5),flush=True)
if __name__=='__main__':
    for tag in sys.argv[1:]:measure(tag)
