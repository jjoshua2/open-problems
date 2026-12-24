"""Pure NumPy version of weighted 3x3 Hubbard lower-bound witness."""
from itertools import product,combinations
from collections import Counter
from fractions import Fraction as F
import numpy as np
pos=[divmod(i,3) for i in range(9)]
def mask(a): return sum(1<<i for i in a)
def basis(ne):
    u=(ne+1)//2;d=ne//2;n=9
    return list(product((mask(a) for a in combinations(range(n),u)),(mask(a) for a in combinations(range(n),d))))
def geometry():
    E=[(i,j,0 if 4 in (i,j) else 1) for i,j in combinations(range(9),2) if sum(abs(a-b) for a,b in zip(pos[i],pos[j]))==1]
    U=[int(x==1)+int(y==1) for x,y in pos]
    return E,U
def coefficients():
    q=100000;p=np.array([172406, 63797, 248041, 568986, 1531892, -10623, 176267, 405418, 6865, -4979, -25284, 2350, -5100, -2758, 5105, -1553, 25750, 35913, 11076],dtype=np.int64)
    assert 4*p[0]+8*p[1]==12*q and 4*p[2]+4*p[3]+p[4]==48*q
    return p,-1509650,q

def gauges():
 # Three D4-related displacements with two inequivalent orbits each.
 out=[]
 for i,j in combinations(range(9),2):
  dx,dy=sorted(abs(a-b) for a,b in zip(pos[i],pos[j]));
  if (dx,dy)==(0,1):k,g=0,2 if 4 in (i,j) else -1
  elif (dx,dy)==(1,1):k,g=1,1 if 4 in (i,j) else -1
  elif (dx,dy)==(0,2):k,g=2,-2 if (sum(v==1 for v in pos[i])==1 and sum(v==1 for v in pos[j])==1) else 1
  else:continue
  out.append((i,j,k,g))
 assert [sum(g for i,j,k0,g in out if k0==k) for k in range(3)]==[0,0,0]
 return out


def sector_coo(ne,p,c):
    E,U=geometry();G=gauges();b=basis(ne);idx={s:i for i,s in enumerate(b)};n=len(b)
    rows=[];cols=[];vals=[]
    def add(i,j,v):
        if v:rows.append(i);cols.append(j);vals.append(int(v))
    for k,(a,d) in enumerate(b):
        z=-c
        for i,t in enumerate(U):
            ni=(a>>i)&1;mi=(d>>i)&1
            z+=int(p[2+t])*ni*mi-int(p[5+t])*(ni+mi)
        for i,j,t,g in G:
            ni=(a>>i)&1;nj=(a>>j)&1;mi=(d>>i)&1;mj=(d>>j)&1
            z+=int(p[8+t])*g*(ni+mi)*(nj+mj)+int(p[11+t])*g*(ni-mi)*(nj-mj)
        add(k,k,z)
        for i,j,t in E:
            mm=(1<<i)|(1<<j);between=((1<<j)-1)^((1<<(i+1))-1)
            if ((a>>i)^(a>>j))&1:add(idx[(a^mm,d)],k,-int(p[t])*(-1)**(a&between).bit_count())
            if ((d>>i)^(d>>j))&1:add(idx[(a,d^mm)],k,-int(p[t])*(-1)**(d&between).bit_count())
        for i,j,t,g in G:
            ni=(a>>i)&1;nj=(a>>j)&1;mi=(d>>i)&1;mj=(d>>j)&1
            mm=(1<<i)|(1<<j);between=((1<<j)-1)^((1<<(i+1))-1);asgn=(-1)**(a&between).bit_count();dsgn=(-1)**(d&between).bit_count()
            if ni!=nj and mi!=mj:
                if ni==mj and nj==mi:add(idx[(a^mm,d^mm)],k,-2*g*int(p[11+t])*asgn*dsgn)
                if ni==mi and nj==mj:add(idx[(a^mm,d^mm)],k,g*int(p[16+t])*asgn*dsgn)
            if t>0:
                if ni!=nj:add(idx[(a^mm,d)],k,-g*int(p[13+t])*asgn)
                if mi!=mj:add(idx[(a,d^mm)],k,-g*int(p[13+t])*dsgn)
    r=np.array(rows,dtype=np.int64);s=np.array(cols,dtype=np.int64);v=np.array(vals,dtype=np.int64)
    assert max(n*n,len(v))<2**63 and int(np.max(np.abs(v)))*len(v)<2**63
    keys=r*n+s;sort=np.argsort(keys);r=r[sort];s=s[sort];v=v[sort];keys=keys[sort]
    assert np.all(keys[1:]>keys[:-1]) # no duplicate entries; all other entries zero
    def lookup(q):
        k=np.searchsorted(keys,q);assert np.all(k<len(keys));assert np.array_equal(keys[k],q);return v[k]
    assert np.array_equal(lookup(s*n+r),v)
    return b,idx,r,s,v,lookup

def reflect_sector(ne,p,c):
    b,ix,row,col,val,lookup=sector_coo(ne,p,c);n=len(b)
    perms=[[(2-x)*3+y for x,y in pos],[x*3+2-y for x,y in pos],[y*3+x for x,y in pos]]
    def f(s,p):
        a=[p[i] for i in range(9) if s>>i&1]
        return mask(a),(-1)**sum(a[i]>a[j] for i in range(len(a)) for j in range(i+1,len(a)))
    maps=[]
    def register(ind,sig):
        assert np.array_equal(ind[ind],np.arange(n)) and np.all(sig*sig[ind]==1)
        # Exact sparse signed permutation conjugation R M R^T = M.
        assert np.array_equal(lookup(ind[row]*n+ind[col]),sig[row]*sig[col]*val)
        maps.append((ind,sig))
    for p0 in perms:
        M={a:f(a,p0) for a in set(x for pair in b for x in pair)}
        ind=np.array([ix[(M[a][0],M[d][0])] for a,d in b],dtype=np.int64)
        sig=np.array([M[a][1]*M[d][1] for a,d in b],dtype=np.int64)
        register(ind,sig)
    if ne%2==0:register(np.array([ix[(d,a)] for a,d in b],dtype=np.int64),np.ones(n,dtype=np.int64))
    X,Y,D=maps[:3]
    def compose(A,B):
        a,s=A;b,t=B;return a[b],t*s[b]
    def equal(A,B):return all(np.array_equal(x,y) for x,y in zip(A,B))
    assert equal(compose(X,Y),compose(Y,X)) and equal(compose(D,compose(X,D)),Y) and equal(compose(D,compose(Y,D)),X)
    if len(maps)==4:assert all(equal(compose(maps[3],m),compose(m,maps[3])) for m in maps[:3])
    def group(which,parity):
        result=[]
        for bits in product((0,1),repeat=len(which)):
            ind=np.arange(n);sig=np.ones(n,dtype=np.int64);chi=1
            for b0,j,s0 in zip(bits,which,parity):
                if b0:
                    ii,ss=maps[j];sig=sig*ss[ind];ind=ii[ind];chi*=s0
            result.append((ind,sig*chi))
        return result
    total=0
    for ex,ey in [(-1,-1),(-1,1),(1,1)]:
        for ed in ((-1,1) if ex==ey else (0,)):
            for ez in ((-1,1) if len(maps)==4 else (0,)):
                which=[0,1];parity=[ex,ey]
                if ed:which.append(2);parity.append(ed)
                if ez:which.append(3);parity.append(ez)
                # Check commuting generators for this selected subspace explicitly.
                # D swaps X and Y globally; it is used only with equal X,Y parity, where it preserves the joint subspace.
                g=group(which,parity);visited=set();ci=np.full(n,-1,dtype=np.int64);amp=np.zeros(n,dtype=np.int64);ncol=0
                for i in range(n):
                    if i in visited:continue
                    orb=[int(ind[i]) for ind,sig in g];visited.update(orb);vec=Counter()
                    for j,(_,sig) in zip(orb,g):vec[j]+=int(sig[i])
                    vec={j:w for j,w in vec.items() if w}
                    if not vec:continue
                    z=abs(next(iter(vec.values())));assert {abs(w) for w in vec.values()}=={z}
                    for j,w in vec.items():
                        assert ci[j]==-1;ci[j]=ncol;amp[j]=w//z
                    ncol+=1
                assert len(visited)==n
                if ncol==0:continue
                assert np.all((ci>=0)==(amp!=0)) and np.all(np.abs(amp)<=1)
                for j,s0 in zip(which,parity):
                    ind,sig=maps[j]
                    assert np.array_equal(ci[ind],ci) and np.array_equal(sig*amp,s0*amp[ind])
                # V has one nonzero at most per row, so columns have disjoint supports.
                # Positive norms and exact generator equations prove independent sector eigenvectors.
                assert np.all(np.bincount(ci[ci>=0],minlength=ncol)>0)
                total+=ncol*(2 if ex!=ey else 1)
                keep=(ci[row]>=0)&(ci[col]>=0)
                M0=np.zeros((ncol,ncol),dtype=np.int64)
                np.add.at(M0,(ci[row[keep]],ci[col[keep]]),amp[row[keep]]*amp[col[keep]]*val[keep])
                # Direct contraction is exact: each projected matrix entry is a sum of at most len(val) signed entries,
                # whose absolute values' sum is bounded before projection by len(val)*max(abs(val)).
                assert np.array_equal(M0,M0.T)
                yield (ex,ey,ed,ez),M0
    assert total==n,(ne,total,n)

def cert():
    p,c,q=coefficients();margins=[]
    for ne in range(19):
        for sec,M0 in reflect_sector(ne,p,c):
            assert np.array_equal(M0,M0.T)
            S=2**14
            while int(np.max(np.diag(M0)))*S*S>=2**52:S//=2
            R=np.rint(np.linalg.cholesky(M0.astype(float)-np.eye(len(M0))*500)*S).astype(np.int64)
            rowsum=np.zeros(len(R),dtype=np.int64)
            for k in range(0,len(R),256):
                chunk=R[:,k:k+256]
                assert int(np.max(abs(chunk)))**2*chunk.shape[1]<2**63
                part=np.sum(chunk*chunk,axis=1)
                assert np.max(part)<2**53 and np.max(rowsum)<2**53
                rowsum+=part
            rowmax=int(np.max(rowsum));assert rowmax<2**53
            rr=R.astype(float);Q=rr@rr.T
            assert np.array_equal(Q,np.rint(Q)) and np.max(abs(Q))<2**53
            assert int(np.max(abs(M0)))*S**2+rowmax<2**63
            D=M0*S**2-Q.astype(np.int64)
            assert np.array_equal(D,D.T) and int(np.max(abs(D)))*len(D)*2<2**63
            margin=int(np.min(2*np.diag(D)-np.sum(abs(D),axis=1)))
            assert margin>0,(ne,sec,len(M0),S,margin)
            margins.append((ne,sec,len(M0),S,rowmax,margin))
    assert len(margins)==125 and min(x[-1] for x in margins)>0
    return (F(c,q)+F(7,8)*F(int(4*p[5]+4*p[6]+p[7]),q))/6

def coverage(L=8,M=8):
    p,c,q=coefficients();E,U=geometry();cov=Counter();uc=Counter();mc=Counter()
    G={tuple(sorted(((x,y),((x+i)%L,(y+j)%M)))) for x,y in product(range(L),range(M)) for i,j in [(1,0),(0,1)]}
    assert len(G)==2*L*M
    for x,y in product(range(L),range(M)):
        sites=[((x+i)%L,(y+j)%M) for i,j in pos];assert len(set(sites))==9
        for i,j,t in E:cov[tuple(sorted((sites[i],sites[j])))]+=int(p[t])
        for i,v in enumerate(sites):uc[v]+=int(p[2+U[i]]);mc[v]+=int(p[5+U[i]])
    assert cov=={k:6*q for k in G}
    assert uc=={v:48*q for v in product(range(L),range(M))}
    assert mc=={v:int(4*p[5]+4*p[6]+p[7]) for v in product(range(L),range(M))}
    gc=Counter()
    for x,y in product(range(L),range(M)):
        sites=[((x+i)%L,(y+j)%M) for i,j in pos]
        for i,j,t,g in gauges():gc[(t,*sorted((sites[i],sites[j])))]+=g
    assert gc and all(v==0 for v in gc.values())
if __name__=='__main__':
    coverage();print(cert())
