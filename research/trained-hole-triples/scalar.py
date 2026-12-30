"""Evaluate a one-dimensional replacement within the frozen parent triples."""
from core import *
center=np.median(A[fit])
weight=S*np.exp(center-A)
idx={k:i for i,k in enumerate(allmom)}
def label(w):
    columns=list(occ)
    for h,p in w:columns[occ.index(h)]=p
    return tuple(idx[t] for t in columns)
def feature(rows,table,coef=None):
    labels={():0}
    x,y=np.array([[labels.setdefault(w,len(labels)) for w in z] for z in table]).T
    cols=np.array([label(w) for w in labels])
    scale=64.**(-n/2) if hub else 1./math.sqrt(math.factorial(n))
    grid=dk*np.array(allmom).T
    ret=np.zeros(len(table)) if coef is None else np.zeros((len(rows),coef.shape[1]))
    maximum=0.
    for first in range(0,len(rows),64):
        jj=rows[first:first+64]
        def matrices(r):
            v=np.exp(1j*(r@grid)).transpose(0,2,1)
            # Bound the temporary allocation at large n.
            part=max(1,2000000//(len(jj)*n*n))
            return np.concatenate([np.linalg.det(v[:,cols[k:k+part],:]) for k in range(0,len(cols),part)],axis=1)*scale
        up=matrices(X[jj,:n]);dn=matrices(X[jj,n:])
        w=weight[jj]
        f=up[:,x]*dn[:,y]*w[:,None]
        if coef is None:
            ret+=f.real.sum(0)
        else:
            z=f@coef
            maximum=max(maximum,float(abs(z.imag).max()))
            ret[first:first+len(jj)]=z.real
    if coef is not None:
        assert maximum<1e-6*max(1e-12,abs(ret).max()),(maximum,abs(ret).max())
    return ret/len(rows) if coef is None else ret

zero=feature(np.arange(len(E)),[((),())],np.ones((1,1)))[:,0]
mean=zero[fit].mean()
norm=np.mean(zero[fit]**2)
c0=mean/norm
note("overlap",mean/np.sqrt(norm),zero[test].mean()/np.sqrt(np.mean(zero[test]**2)))
assert abs(mean)>1e-16
frozen=np.load("fixed/direction.npz")
assert center==float(frozen["center"]) and np.isclose(c0,float(frozen["c0"]),rtol=1e-9,atol=1e-16)
T2=frozen["T2"];old=frozen["old"]
product,connected,_,leading=coefficients(T2)
pred=product+connected
def scalar(pred):
    return float((pred@old)/(pred@pred))
def correction(pred):
    return (1-scalar(pred))*pred
rates=dict(predicted=scalar(pred),leading=scalar(leading))
note("fractions already present",rates)
D={"scalar":correction(pred),"reverse":-correction(pred),"leading_scalar":correction(leading)}
coef=c0*np.stack(list(D.values()),axis=1)
assert np.isfinite(coef).all()
# Evaluate the quadratic terms exactly in the finite correction space
# and the linear terms using held-out parent local energies.
def hessian(zlist,amp):
    # Convert the excited-column order to canonical ascending orbital order.
    M=len(allmom)
    q=[];phase=[];diag=[]
    for z in zlist:
        cols=label(z[0])+tuple(i+M for i in label(z[1]))
        phase.append(parity(cols))
        q.append(sum(1<<i for i in cols))
        v=sum(kinetic(allmom[i%M]) for i in cols)
        if hub:v+=8*n*n/64
        else:
            v-=N*(2.837297479480619 if dim==3 else 3.900264920001956)/(2*L)
            v-=sum(coul(minus(allmom[i%M],allmom[j%M])) for i,j in itertools.combinations(cols,2) if i//M==j//M)
        diag.append(v)
    assert len(set(q))==len(q)
    C=amp*np.asarray(phase)[:,None]
    out=C*np.array(diag)[:,None]
    def remove(bits):
        p=bits&-bits
        return p.bit_length()-1,(bits-p).bit_length()-1
    def element(i,j):
        if i//M!=j//M:return 0.
        return coul(minus(allmom[i%M],allmom[j%M]))
    def sign(bits,i,j):
        return (-1)**((bits&((1<<j)-(2<<i))).bit_count())
    # The only off-diagonal contributions at fixed total momentum replace two orbitals.
    for r,x in enumerate(q):
        for c in range(r):
            y=q[c]
            if (x^y).bit_count()!=4:continue
            i,j=remove(x&~y);k,l=remove(y&~x)
            a=element(i,k)-element(i,l)
            if a:
                a*=sign(x,i,j)*sign(y,k,l)
                out[r]+=a*C[c];out[c]+=a*C[r]
    return np.sum(C*out,axis=0)/sites
hh=hessian(T,coef)
nn=np.sum(coef*coef,axis=0)
note("finite Hamiltonian complete",hh/nn)
ratio=feature(np.where(test)[0],T,coef)
nt=B-B//3
e=E[test]
def chain(x):return x.reshape(-1,nt).mean(0)
def se(x):return float(np.std(x,ddof=1)/np.sqrt(len(x)))
def jack(y):return float(np.std(y,ddof=0)*math.sqrt(len(y)-1))
def reduce(a):
    v=chain(a)
    return (v.sum()-v)/(nt-1)
mu=e.mean()
err=se(chain(e))
quality=abs(mu-parent["bar"])/np.hypot(err,parent["se"])
w0=zero[test]**2
def ess(w):return float(np.sum(w)**2/np.sum(w*w))
results={"rates":rates,"pr":job,"sha256":digest,"nfit":int(fit.sum()),"ntest":len(e),"chains":nt,
    "bare_error":error,"parent":float(mu),"chain_se":err,"z_parent":float(quality),
    "ntriples":len(T),"npairs":len(pairs),"sea_fit":float(mean/np.sqrt(norm)),
    "sea_test":float(zero[test].mean()/np.sqrt(w0.mean())),"norm_ess":ess(w0),
    "sea_z":float(abs(zero[test].mean())/se(chain(zero[test]))),
    "norm_max_share":float(w0.max()/w0.sum()),"arms":{}}
for j,name in enumerate(D):
    y=ratio[:,j]
    def gain(e0,q,t,w):
        return (2*(e0*q-t)+w*(e0*nn[j]-hh[j]))/(1+2*q+w*nn[j])
    delta=gain(mu,y.mean(),np.mean(e*y),w0.mean())
    sd=jack(gain(reduce(e),reduce(y),reduce(e*y),reduce(w0)))
    empirical=np.mean(y*y)
    expected=nn[j]*w0.mean()
    dev=np.abs((e-mu)*y)
    row=dict(gain=float(delta),se=sd,energy=float(mu-delta),norm=float(expected),
             sampled_norm=float(empirical),norm_ratio=float(empirical/expected),
             linear=float(-2*np.mean((e-mu)*y)),peak_share=float(dev.max()/dev.sum()))
    results["arms"][name]=row
note("held out")
print("RESULT",json.dumps(results,allow_nan=False))
Path("result.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
