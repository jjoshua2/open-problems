import ctypes, numpy as np, time, json, sys
lib=ctypes.CDLL('/workspace/hub183/j06/research/effort-trial-entries/j1j2-8x8-j06/libstate.so')
lib.qmbl_init.argtypes=[ctypes.c_char_p]
assert lib.qmbl_init(b'/workspace/hub183/j06/research/effort-trial-entries/j1j2-8x8-j06/params.bin')==0
lib.logpsi.argtypes=[ctypes.c_void_p, ctypes.c_int, ctypes.c_int, ctypes.c_void_p, ctypes.c_void_p]

def logpsi(X):
    X=np.ascontiguousarray(X, dtype=np.int8)
    n=len(X)
    re=np.zeros(n); im=np.zeros(n)
    lib.logpsi(X.ctypes.data, n, 64, re.ctypes.data, im.ctypes.data)
    return re, im

N=64
bonds=[]
for x in range(8):
    for y in range(8):
        s=lambda a,b: ((x+a)%8)*8 + (y+b)%8
        i=x*8+y
        for (a,b),J in [((1,0),1.0),((0,1),1.0),((1,1),0.6),((1,-1),0.6)]:
            bonds.append((i, s(a,b), J))

def local(x, scale):
    # x: (64,) +-1
    flips=[]
    diag=0.0
    for i,j,J in bonds:
        if x[i]==x[j]:
            diag += J
        else:
            diag -= J
            flips.append((i,j,J))
    cfgs=[x]
    for i,j,J in flips:
        y=x.copy(); y[i]*=-1; y[j]*=-1; cfgs.append(y)
    re,im=logpsi(np.array(cfgs, dtype=np.int8))
    e=diag
    for k,(i,j,J) in enumerate(flips):
        ratio=np.exp(re[k+1]-re[0]) * np.cos(im[k+1]-im[0])
        e += scale * J * ratio
    return e

rng=np.random.default_rng(7)
# start neel-like with 32 up
x=np.ones(N, dtype=np.int8)
x[32:]=-1
rng.shuffle(x)
re,_=logpsi(x[None,:])
lp=re[0]
acc=0; tot=0
for step in range(400):
    ups=np.flatnonzero(x>0); dns=np.flatnonzero(x<0)
    i=rng.choice(ups); j=rng.choice(dns)
    y=x.copy(); y[i]*=-1; y[j]*=-1
    r,_=logpsi(y[None,:])
    tot+=1
    if np.log(rng.random()) < 2*(r[0]-lp):
        x=y; lp=r[0]; acc+=1
print('burn acc', acc/tot, 'lp', lp)
# measure
vals=[]
t=time.time()
for step in range(40):
    for _ in range(8):
        ups=np.flatnonzero(x>0); dns=np.flatnonzero(x<0)
        i=rng.choice(ups); j=rng.choice(dns)
        y=x.copy(); y[i]*=-1; y[j]*=-1
        r,_=logpsi(y[None,:])
        if np.log(rng.random()) < 2*(r[0]-lp):
            x=y; lp=r[0]
    vals.append((local(x, 0.0), local(x, 2.0)))
vals=np.array(vals)
vals=np.array(vals)
diag=vals[:,0]; full=vals[:,1]; off=full-diag
for name,scale in [('SdotS',0.5),('pauli',2.0)]:
    e=diag+ (scale/2.0)*off
    print(name, 'total', e.mean(), 'per site', e.mean()/64, 'std', e.std())
print('diag', diag.mean(), 'off_at_2', off.mean(), 'n', len(vals), 'sec', time.time()-t)
