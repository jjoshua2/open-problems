import time, math, json, hashlib, resource, gc
import numpy as np
from scipy.linalg import eigvalsh
START=time.monotonic()
P=65521
assert all(P%d for d in range(2,math.isqrt(P)+1)) and 8%P and 16%P
def guard():
    if time.monotonic()-START>650 or resource.getrusage(resource.RUSAGE_SELF).ru_maxrss>1800000:raise RuntimeError("cap")
def hom(n,d):
    if n==1:
        yield (d,)
    else:
        for i in range(d+1):
            for t in hom(n-1,d-i):yield (i,)+t
def permute(t,p):
    out=[0]*len(t)
    for i,j in enumerate(p):out[j]=t[i]
    return tuple(out)
perms=[tuple((sgn*i+s)%8 for i in range(8)) for s in range(8) for sgn in [-1,1]]
assert len(set(perms))==16
masks=[m for m in range(256) if m.bit_count()==4]
def maskperm(m,p):return sum(((m>>i)&1)<<p[i] for i in range(8))
reps=sorted(set(min(maskperm(m,p) for p in perms) for m in masks))
assert len(reps)==8
stabs={m:[p for p in perms if maskperm(m,p)==m] for m in reps}
sizes={m:16//len(stabs[m]) for m in reps};assert sum(sizes.values())==70
def cycles(p):
    seen=set();r=[]
    for i in range(8):
        if i in seen:continue
        j=i;k=0
        while j not in seen:seen.add(j);k+=1;j=p[j]
        r.append(k)
    return r
def char(p,d):
    v=[0]*(d+1);v[0]=1
    for c in cycles(p):
        for k in range(c,d+1):v[k]+=v[k-c]
    return v[d]
def dim(stab,d,relative=True):
    x=sum(char(p,d)-(char(p,d-1) if relative and d else 0) for p in stab)
    assert x%len(stab)==0
    return x//len(stab)
def sha(a):
    return hashlib.sha256(np.asarray(a,dtype='<i8').tobytes(order='C')).hexdigest()
def pivots(A):
    # row elimination, keeping original row indices and pivot columns; nonzero pivot product is determinant of ordered selected minor.
    B=A%P
    nr,nc=B.shape;rows=np.arange(nr);r=0;cols=[];ps=[]
    for j in range(nc):
        if r==nr:break
        nz=np.flatnonzero(B[r:,j])
        if not len(nz):continue
        i=r+int(nz[0])
        if i!=r:
            B[[r,i],:]=B[[i,r],:];rows[[r,i]]=rows[[i,r]]
        p=int(B[r,j]);ps.append(p);cols.append(j)
        if r+1<nr:
            fs=(B[r+1:,j]*pow(p,-1,P))%P
            B[r+1:,j:]=(B[r+1:,j:]-fs[:,None]*B[r,j:])%P
        r+=1
    product=math.prod(ps)%P
    assert product!=0 and not np.any(B[r:,:])
    return cols,rows[:r].tolist(),ps,product
data=[];loc_prev=None;Pprev=None
fact=lambda n:math.prod(math.factorial(x) for x in n)
total_local=0;total_rel=0
for d in range(7):
    guard()
    loc=list(hom(8,d));idx={n:i for i,n in enumerate(loc)}
    rel=list(hom(7,d));irel={n:i for i,n in enumerate(rel)}
    assert len(loc)==math.comb(d+7,7) and len(rel)==math.comb(d+6,6)
    # 8^d*pi projection in local homogeneous monomial chart, exact integer recurrence
    if d==0:
        Pmat=np.ones((1,1),dtype=np.int64)
    else:
        ip={n:i for i,n in enumerate(loc_prev)}
        maps=[]
        for j in range(8):
            maps.append(np.array([idx[tuple(n[k]+(k==j) for k in range(8))] for n in loc_prev],dtype=np.int64))
        Pmat=np.zeros((len(loc),len(loc)),dtype=np.int64)
        assert 14**d<2**63
        for c,n in enumerate(loc):
            i=next(k for k,x in enumerate(n) if x)
            prev=tuple(n[k]-(k==i) for k in range(8));z=Pprev[:,ip[prev]]
            for j,mapj in enumerate(maps):Pmat[mapj,c]+=(7 if i==j else -1)*z
        # exact uniform annihilator sum derivatives; verifies relative polynomial, all columns.
        deriv=np.zeros((len(loc_prev),len(loc)),dtype=np.int64)
        for j,mapj in enumerate(maps):
            deriv+=(np.asarray([n[j]+1 for n in loc_prev],dtype=np.int64)[:,None])*Pmat[mapj,:]
        assert not np.any(deriv)
        del deriv
    assert np.max(abs(Pmat))<=14**d
    # exact quotient monomial x8=-sum(remaining x); construct sparse column lists
    qcol=[]
    for n in loc:
        p=n[7];vals=[]
        for k in hom(7,p):
            nn=tuple(n[i]+k[i] for i in range(7))
            vals.append((irel[nn],(-1)**p*math.factorial(p)//fact(k)))
        qcol.append(vals)
    degree_local=degree_rel=0
    for m in reps:
        guard()
        stab=stabs[m];seen=set();orbits=[]
        for n in loc:
            if n in seen:continue
            orb=sorted(set(permute(n,p) for p in stab));assert n==orb[0]
            seen.update(orb);orbits.append([idx[x] for x in orb])
        assert len(seen)==len(loc)
        dl=dim(stab,d,False);dr=dim(stab,d,True);assert len(orbits)==dl
        Q=np.zeros((len(rel),len(orbits)),dtype=np.int64)
        for j,orb in enumerate(orbits):
            for n in orb:
                for i,v in qcol[n]:Q[i,j]+=v
        cols,rows,ps,det=pivots(Q)
        assert len(cols)==dr,(m,d,dr,len(cols))
        # physical Gram of projected columns; no orthogonalization assumption:
        # pi orthogonal w.r.t. factorial inner product, hence <pi O_i, pi O_j>=<O_i,pi O_j>.
        # 8^d * physical norm matrix includes electronic orbit number.
        sel=[orbits[j] for j in cols];selected_rows=np.array([o[0] for o in sel],dtype=np.int64)
        W=np.array([sizes[m]*len(o)*fact(loc[o[0]]) for o in sel],dtype=np.int64)
        assert max(W,default=0)*len(stab)*14**d<2**63
        G=np.empty((dr,dr),dtype=np.int64)
        for j,o in enumerate(sel):
            G[:,j]=W*np.sum(Pmat[np.ix_(selected_rows,o)],axis=1,dtype=np.int64)
        assert np.array_equal(G,G.T) and np.all(np.diag(G)>0)
        # normalize only for descriptive floating condition, not proof of rank/metric PSD
        H=G.astype(float)
        diag=np.sqrt(np.diag(H));H/=diag[:,None];H/=diag[None,:]
        ev=eigvalsh(H,check_finite=False) if dr else np.array([])
        cond=float(ev[-1]/ev[0]) if dr and ev[0]>0 else None
        Qs=Q[:,cols]
        item=dict(d=d,m=m,stab=len(stab),mask_orbit=sizes[m],local=dl,relative=dr,selected=[[int(x) for x in loc[o[0]]] for o in sel],selected_indices=cols,minor_rows=rows,mod_pivots=ps,minor_det=det,quotient_sha=sha(Qs),quotient_nnz=int(np.count_nonzero(Qs)),gram_sha=sha(G),gram_nnz=int(np.count_nonzero(G)),gram_max=str(int(np.max(abs(G),initial=0))),gram_den=str(8**d),numeric_min=float(ev[0]) if dr else None,numeric_max=float(ev[-1]) if dr else None,numeric_cond=cond)
        data.append(item)
        degree_local+=dl;degree_rel+=dr
        del G,H,Q,Qs
    total_local+=degree_local;total_rel+=degree_rel
    print("degree",d,degree_local,degree_rel,total_local,total_rel,"seconds",time.monotonic()-START,"rss",resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
    if d==5:assert (total_local,total_rel)==(5763,3510)
    if d==6:assert (total_local,total_rel)==(13383,7620)
    Pprev=Pmat;loc_prev=loc;gc.collect()
summary=dict(prime=P,mask_reps=reps,stabilizers={str(m):len(stabs[m]) for m in reps},local=total_local,relative=total_rel,ratio=total_rel/total_local,row_reduction=1-total_rel/total_local,local_dense_bytes=8*total_local**2,relative_dense_bytes=8*total_rel**2,quotient_nnz=sum(x["quotient_nnz"] for x in data),gram_nnz=sum(x["gram_nnz"] for x in data),largest_block=max(x["relative"] for x in data),max_cond=max(x["numeric_cond"] for x in data if x["numeric_cond"] is not None),max_cond_block=next((x["d"],x["m"]) for x in data if x["numeric_cond"]==max(y["numeric_cond"] for y in data if y["numeric_cond"] is not None)),seconds=time.monotonic()-START,rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
print("SUMMARY",json.dumps(summary),flush=True)
import zlib,base64
raw=json.dumps(data,separators=(',',':')).encode()
print('DATA_SHA256',hashlib.sha256(raw).hexdigest(),len(raw),flush=True)
print('DATA_B64',base64.b64encode(zlib.compress(raw,9)).decode(),flush=True)
