import ctypes, numpy as np, time, sys, json, os
params=sys.argv[1]
nsamp=int(sys.argv[2])
seed=int(sys.argv[3])
burn=int(sys.argv[4])
thin=int(sys.argv[5])
out=sys.argv[6]
lib=ctypes.CDLL('/workspace/hub183/j06/research/effort-trial-entries/j1j2-8x8-j06/libstate.so')
lib.qmbl_init.argtypes=[ctypes.c_char_p]
assert lib.qmbl_init(params.encode())==0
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

def local(x):
    flips=[]; diag=0.0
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
        e += 2.0 * J * ratio
    return e/4.0/64.0

rng=np.random.default_rng(seed)
x=np.ones(N, dtype=np.int8); x[32:]=-1; rng.shuffle(x)
lp=logpsi(x[None,:])[0][0]
ckpt=out+'.ckpt.npz'
start=0
vals=[]
if os.path.exists(ckpt):
    z=np.load(ckpt)
    x=z['x']; lp=float(z['lp']); start=int(z['done']); vals=list(z['vals'])
    rng.bit_generator.state=json.loads(str(z['rng']))
    print('resumed', start, flush=True)

def save(done):
    np.savez(ckpt, x=x, lp=lp, done=done, vals=np.array(vals), rng=json.dumps(rng.bit_generator.state))

t0=time.time()
steps = burn + nsamp*thin
for step in range(start, steps):
    ups=np.flatnonzero(x>0); dns=np.flatnonzero(x<0)
    i=rng.choice(ups); j=rng.choice(dns)
    y=x.copy(); y[i]*=-1; y[j]*=-1
    r=logpsi(y[None,:])[0][0]
    if np.log(rng.random()) < 2*(r-lp):
        x=y; lp=r
    if step>=burn and (step-burn)%thin==0:
        vals.append(local(x))
    if (step+1)%200==0:
        save(step+1)
        print('step', step+1, 'n', len(vals), 'elapsed', round(time.time()-t0,1), flush=True)
save(steps)
v=np.array(vals)
# block error, block 4
b=4
nb=len(v)//b
if nb>=2:
    bm=v[:nb*b].reshape(nb,b).mean(1)
    se=bm.std(ddof=1)/np.sqrt(nb)
else:
    se=float('nan')
res=dict(params=params, n=len(v), mean=float(v.mean()), se_block=float(se), se_naive=float(v.std(ddof=1)/np.sqrt(len(v))), sec=time.time()-t0, seed=seed)
print(json.dumps(res), flush=True)
json.dump(res, open(out,'w'))
np.save(out+'.vals.npy', v)
