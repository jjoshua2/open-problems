import os, time, json, math, hashlib, resource
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh, LinearOperator
start=time.monotonic()
P=Path(__file__).resolve().parent
S=10**12; F=10**9; E=-10605674015784; M=9; K=55
def dump(n,x): (P/n).write_text(json.dumps(x,indent=2)+'\n')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def ceil(a,b):return -((-a)//b)
def guard(label):
    rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    now=time.monotonic()-start
    print(label,now,rss,flush=True)
    assert rss<1.5*1024**2 and now<780
    return now,rss
words=[u|(d<<8) for u in range(256) if u.bit_count()==4 for d in range(256) if d.bit_count()==4]
idx={x:i for i,x in enumerate(words)}
D=[((w&255)&(w>>8)).bit_count() for w in words]
adj=[]; gs=[]
for i,w in enumerate(words):
    a=[]
    for s in (0,8):
        for j in range(7):
            for u,v in [(s+j,s+j+1),(s+j+1,s+j)]:
                if (w>>v)&1 and not (w>>u)&1:
                    w1=w^(1<<v); w2=w1^(1<<u)
                    assert ((w&((1<<v)-1)).bit_count()+(w1&((1<<u)-1)).bit_count())%2==0
                    a.append(idx[w2])
    assert len(a)==len(set(a)); adj.append(a)
    rho=[((w>>j)&1)+((w>>(8+j))&1)-1 for j in range(8)]
    assert sum(rho)==0 and sum(x*x for x in rho)==2*D[i]
    pair=[sum((rho[j]+sgn*rho[7-j])**2 for j in range(4)) for sgn in (1,-1)]
    assert sum(pair)==4*D[i]
    g=[]
    for x in pair:
        n=F*F*x//8; assert n*8==F*F*x
        q=math.isqrt(n);g.append(q+(q*q<n))
    assert sum(x*x for x in g)<=500001000000000000*D[i] and (D[i]>0 or g==[0,0])
    gs.append(g)
assert len(words)==4900 and sum(map(len,adj))==39200
assert all(i in adj[j] for i,a in enumerate(adj) for j in a)
knots={}
for u,floor in zip((0,2,4,5,6,7,8),(-9517540966288,-6225634144683,-4235806999379,-3593490652487,-3103863038099,-2723099919327,-2420831432203)):
    q=[int(x) for x in json.loads((P/f'knot{u}.json').read_text())['q']]
    assert len(q)==4900 and min(q)>0
    lo=min((u*D[i]*q[i]-sum(q[j] for j in adj[i]))*S//q[i] for i in range(4900)); assert lo==floor,(u,lo,floor)
    knots[u]=lo
def lam(u):
    if u<=0:return knots[0]+4*u
    for a,b in zip(list(knots)[:-1],list(knots)[1:]):
        if u<=b*S:
            return (knots[a]*(b*S-u)+knots[b]*(u-a*S))//((b-a)*S)
    return knots[8]
def v(z):return 8*S-ceil(z*500001000000,S)
# Uniform rational analytic barrier; fixed d_r for all r >=100.
theta=Fraction(500001,1000000)
sl=Fraction(knots[6]-knots[5],S)
eps=-Fraction(E,S)-8+Fraction(knots[6],S)+Fraction(1,2)+(2-4*theta)*sl
Aconst=theta*sl
assert 0<sl<Fraction(1,2) and eps>Fraction(1808977685,10**12)
assert Fraction(101,20)>Fraction(1,2)+Fraction(4,102)
assert 5*(2+Fraction(16,102))<11
assert Aconst<Fraction(251,1000) and 4-11*Fraction(251,1000)==Fraction(1239,1000)
d100=Fraction(100,4)-Fraction(1,2)-Fraction(4,101)
d=d100.numerator*S//d100.denominator; tails=[]
dump('analytic.json',dict(epsilon=str(eps),A=str(Aconst),d100_exact=str(d100),d100_floor=d,slack='epsilon+1.239/(r+1)>0 for all r>=100'))

for r in range(99,M,-1):
    z=ceil((r+1)*S*S,d); u=v(z); d=r*S//4-E-8*S+lam(u)
    tails.append([r,z,u,d]); assert d>0
z=ceil((M+1)*S*S,d)
dump('tail.json',dict(knots=knots,rational_barrier='d_r=r/4−1/2−4/(r+1)',pivots=tails,z9=z))
ct=[(p,r) for p in range(M+1) for r in range(M+1-p)]; ci={x:i for i,x in enumerate(ct)}
assert len(ct)==K
n=4900*K; nums=np.arange(n,dtype=np.int32).reshape(4900,K)
rr=[nums.ravel()]; cc=[nums.ravel()]
di=np.array([(8*D[i]*S+p*S//4+r*S//4-E-8*S)/S-(z*500001000000*D[i]/S**2 if p+r==M else 0) for i in range(4900) for p,r in ct])
vv=[di]
ei=np.array([(i,j) for i,a in enumerate(adj) for j in a],dtype=np.int32)
rr.append(nums[ei[:,0]].ravel());cc.append(nums[ei[:,1]].ravel());vv.append(-np.ones(39200*K))
garr=np.asarray(gs,dtype=np.float64)/F
for k,(p,r) in enumerate(ct):
    for g,c in enumerate((p,r)):
        nxt=(p+1,r) if g==0 else (p,r+1)
        if nxt not in ci:continue
        l=ci[nxt]; data=-garr[:,g]*math.sqrt(c+1)
        rr.extend([nums[:,k],nums[:,l]]); cc.extend([nums[:,l],nums[:,k]]); vv.extend([data,data])
A=coo_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))),shape=(n,n)).tocsr();A.eliminate_zeros(); del rr,cc,vv
assert (A-A.T).nnz==0
# Freeze matrix ingredients before fixed proposal
dump('basis.json',dict(words=words,counts=ct,D=D,adj=adj,g_ticks=gs,target_ticks=E,K=K))
guard('exact construction')
ones=np.ones(n); ts=time.monotonic(); A@ones; elapsed=time.monotonic()-ts
forecast=2*elapsed*(250*32+32)+120
dump('preflight.json',dict(matvec_seconds=elapsed,forecast=forecast,remaining=899-(time.monotonic()-start),nnz=A.nnz,n=n))
assert forecast<899-(time.monotonic()-start)
calls=0
def mv(x):
    global calls
    calls+=1
    if calls%32==0:guard('matvec '+str(calls))
    return A@x
vals,V=eigsh(LinearOperator((n,n),matvec=mv,dtype=np.float64),k=1,which='SA',ncv=32,tol=1e-11,maxiter=250,v0=ones/np.linalg.norm(ones))
vec=V[:,0]; vec*=1 if vec[np.argmax(np.abs(vec))]>0 else -1
raw=vec*np.tile([math.sqrt(math.factorial(p)*math.factorial(r)) for p,r in ct],4900)
np.save(P/'raw.npy',raw)
guard('sole solve')
if not np.isfinite(raw).all() or not np.all(raw>0):
    dump('result.json',dict(status='NONWIN',reason='sole eigsh proposal has nonpositive or nonfinite component',calls=calls,numeric_eval=float(vals[0]),negative=int((raw<0).sum()),zero=int((raw==0).sum())))
    raise SystemExit(0)
mx=float(raw.max());ma,mb=mx.as_integer_ratio();q=[]
for x in raw:
    a,b=float(x).as_integer_ratio();q.append((2*(1<<50)*a*mb+ma*b)//(2*ma*b))
np.asarray(q,dtype='<i8').tofile(P/'q.bin')
(P/'QFREEZE.sha256').write_text(sha(P/'q.bin')+'  q.bin\n'+sha(P/'raw.npy')+'  raw.npy\n')
if min(q)<=0:
    dump('result.json',dict(status='NONWIN',reason='rounded q has zero',calls=calls,qmin=min(q),qmax=max(q)))
    raise SystemExit(0)
guard('freeze')
mn=None; bad=0; mi=-1; rows=[]
for i in range(4900):
    base=i*K
    for k,(p,r) in enumerate(ct):
        x=base+k; rank=p+r
        diag=(8*D[i]*S+rank*S//4-E-8*S)*S-(z*500001000000*D[i] if rank==M else 0)
        o=diag*q[x]-S*S*sum(q[j*K+k] for j in adj[i])
        for g,c in enumerate((p,r)):
            up=(p+1,r) if g==0 else (p,r+1)
            dn=(p-1,r) if g==0 else (p,r-1)
            a=(q[base+ci[up]] if up in ci else 0)+(c*q[base+ci[dn]] if c else 0)
            o-=(S*S//F)*gs[i][g]*a
        if mn is None or o<mn: mn=o;mi=x
        bad+=o<=0
        rows.append(str(o))
    if i%256==0:guard('rows '+str(i*K))
(P/'rows.txt').write_text('\n'.join(rows)+'\n')
elapsed,rss=guard('end')
dump('result.json',dict(status='PASS' if bad==0 else 'NONWIN',target_ticks=E,rows=n,bad=bad,min_row=str(mn),min_index=mi,qmin=min(q),qmax=max(q),calls=calls,numeric_eval=float(vals[0]),elapsed=elapsed,rss=rss))
