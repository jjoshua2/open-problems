"""Build standalone wavefunctions. No local-energy calls or additional determinants."""
from fetch import ROOT
from pack_windows import make
from pack_grouped import grouped
from hashlib import sha256

# Pooled coefficients, from the old-orbit fit only. Freeze across both sizes.
BETA,GAMMA=.018838788047658706,.007722356410644014
def replace(code,old,new):
    if code.count(old)!=1: raise ValueError((old,code.count(old)))
    return code.replace(old,new)

def extend(c):
    # Preserve both signed logs, including when the response is zero.
    for a,b in [
      ('struct Val { double l; int sg; };','struct Val { double l; int sg; double base=-INFINITY; int sign0=1; };'),
      ('csign(c)};', 'csign(c), c.lpsi0, c.sg0};'),
      ('+ log(fabs(f)), sg};','+ log(fabs(f)), sg, c.lpsi0 + log(fabs(r)), c.sg0 * (r < 0 ? -1 : 1)};'),
      ('good ? csign(*c) : 1};','good ? csign(*c) : 1, good ? c->lpsi0 : -INFINITY, good ? c->sg0 : 1};'),
      ('sg * (f < 0 ? -1 : 1)}, 1);','sg * (f < 0 ? -1 : 1), l, sg}, 1);'),
      ('csign(*c)};', 'csign(*c), c->lpsi0, c->sg0};'),
      ('out (n, 2): log|psi|, phase','out (n, 4): log|psi|, sign, log|bare|, bare sign'),
      ('out[2 * r] = v.l; out[2 * r + 1] = v.sg * extra < 0 ? M_PI : 0.0;',
       'out[4*r] = v.l; out[4*r+1] = v.sg * extra; out[4*r+2] = v.base; out[4*r+3] = v.sign0 * extra;'),
      ('auto& c = h->slot[r];', 'scr.who = nullptr; auto& c = h->slot[r];'),
      ('auto& c = h->loc[omp_get_thread_num()];','scr.who = nullptr; auto& c = h->loc[omp_get_thread_num()];')]:
        c=replace(c,a,b)
    return c

def pack(ly,w):
    src=ROOT/(f'window{ly}' if len(w)>1 else 'window_single32')
    make(ly,tuple(range(len(w))),w,src.name)
    d=ROOT/(f'ratio{ly}' if len(w)>1 else 'ratio_single32');d.mkdir(exist_ok=True)
    code=(src/'host_state.py').read_text()
    code='"""Signed stripe window with a bounded correction from the bare and corrected sums.\n'+code[code.index('    python op_verify'):]
    code=code[:code.index('    def one(')]+f'''    def one(h,x,_keep=keep):
        out = np.empty((len(x),4))
        lib.host_logpsi(h,ctypes.c_int64(len(x)),x.ctypes.data_as(VP),out.ctypes.data_as(VP))
        return out.T
    lx,ly = map(int,d["lattice"])
    w = np.asarray({w})[:,None]
    beta,gamma = {BETA},{GAMMA}
    def logpsi(x):
        q = np.ascontiguousarray(x,np.int8).reshape(-1,2,lx,ly)
        l,s,z,t = np.empty((4,nb,len(q)))
        for j,h in enumerate(hosts):
            a,b = q[...,ly-j:],q[...,:ly-j]
            parity = 1-2*((a.sum(-1,dtype=int)*b.sum(-1,dtype=int)).sum((1,2))%2)
            l[j],s[j],z[j],t[j] = one(h,np.ascontiguousarray(np.concatenate([a,b],-1)))
            s[j] *= parity
            t[j] *= parity
        pivot = np.maximum(l.max(0),z.max(0))
        pivot = np.where(np.isfinite(pivot),pivot,0.)
        A = (w*s*np.exp(l-pivot)).sum(0)
        B = (w*t*np.exp(z-pivot)).sum(0)
        # r = 2(1-B/A). Homogeneous form stays finite at a cancellation.
        v = 2*(A-B)
        den = A*A + v*v
        delta = np.divide((beta*A+gamma*v)*v,den,out=np.zeros_like(A),where=den>0)
        with np.errstate(divide="ignore"):
            return pivot+np.log(abs(A))+np.log1p(delta)+1j*np.where(A<0,np.pi,0.)
    return logpsi
'''
    cpp=extend((src/'fast_host.cpp').read_text())
    for k,v in [('host_state.py',code.encode()),('fast_host.cpp',cpp.encode()),('state.npz',(src/'state.npz').read_bytes())]:
        p=d/k
        if p.exists() and p.read_bytes()!=v:raise FileExistsError(p)
        p.write_bytes(v)
        print(d.name,k,sha256(v).hexdigest())
if __name__=='__main__':
    grouped()
    pack(16,(1,)*8)
    pack(32,(1,2**.5,1))
    pack(32,(1,))
