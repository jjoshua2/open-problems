"""Finite BCC reciprocal stars at rs=90 for equal cells, untwisted and spin balanced."""
from phonons import *
def measure(x,g):
    n=54
    v=[]
    for i in range(0,len(x),256):
        z=np.exp(1j*(x[i:i+256].reshape(-1,n,3)@g.T))
        a=z[:,:27].sum(1);b=z[:,27:].sum(1)
        v.append(np.stack([(abs(a+b)**2).mean(1)/n,(abs(a-b)**2).mean(1)/n],1))
    return np.vstack(v)
def run():
    x,L,k,w,A,T,U,phase,P,om,G=modes(3,3);n=len(x)
    s=np.array([1]*27+[-1]*27)
    out={}
    for q in [1,2]:
        h=np.array([a for a in product([-1,0,1],repeat=3) if a>(0,0,0) and np.dot(a,a)==q])
        g=h*6*np.pi/L[0,0];a=np.cos(x@g.T)*np.exp(-np.einsum('xi,yij,xj->yx',g,G,g)/(2*np.sqrt(90)))
        r=dict(neel=[a.sum(0).mean(),(s@a).mean()])
        for key in ['second','post']:
            y=np.load('../banks/restart'+key+'.npy',mmap_mode='r');b=measure(y[:,:,7:].reshape(-1,162),g).reshape(*y.shape[:2],2).mean(1)
            def stat(b):return np.stack([b.mean(0),b.std(0,ddof=1)/np.sqrt(len(b))],1).tolist()
            r[key]=dict(all=stat(b),bcc=stat(b[::2]),uniform=stat(b[1::2]))
        out[9*q]=r
    print(out)
    (dest/'peaks.json').write_text(json.dumps(out,indent=1))
if __name__=='__main__':run()
