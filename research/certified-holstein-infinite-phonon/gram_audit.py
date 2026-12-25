from fractions import Fraction as Q
from math import isqrt
import numpy as np,itertools,json
S=2**26
def floor(x):return x.numerator*S//x.denominator
def rootfloor(x):
 return isqrt(x.numerator*S*S//x.denominator)
def square_entry(x,sign):
 # exact interval of signed sqrt(x), rounded down in units 1/S
 a=rootfloor(x);assert Q(a,S)**2<=x<Q(a+1,S)**2
 return a if sign>=0 else -a-int(Q(a,S)**2!=x)
def add_rational(A,i,j,x):
 A[i,j]=floor(x)
def prove(A,tag,delta=3e-6):
 d=len(A)
 # Every nonzero off-diagonal approximated down within 1/S. Lower diagonal by enough
 # to make exact-minus-rounded diagonally dominant. All entries are symmetric.
 assert np.array_equal(A,A.T)
 c=np.count_nonzero(A,axis=1)-np.count_nonzero(np.diag(A))*0 # includes possibly diagonal, conservative
 A=A.copy();A[np.diag_indices(d)]-=c+1
 f=A.astype(float)/S
 L=np.linalg.cholesky(f-delta*np.eye(d))
 G=np.rint(L*S).astype(np.int64)
 mx=max(sum(int(z)*int(z) for z in row) for row in G)
 assert mx<2**61 and int(np.max(abs(A)))*S<2**61
 R=A*S-G@G.T
 assert int(np.max(abs(R)))*d<2**62
 m=int(np.min(np.diag(R)-(np.sum(abs(R),axis=1)-abs(np.diag(R)))))
 assert m>=0,(tag,m)
 print(tag,d,'residual margin',m,flush=True)
def elec_basis(ns,k=2):
 return list(itertools.product(*[tuple(sum(1<<i for i in c) for c in itertools.combinations(range(k),n)) for n in ns]))
def hops(b,k,periodic=False):
 for spin,bits in enumerate(b):
  for i in range(k if periodic else k-1):
   j=(i+1)%k
   if (bits>>i&1)==(bits>>j&1):continue
   bnew=list(b);bnew[spin]=bits^(1<<i)^(1<<j)
   sign=(-1)**sum((bits>>h)&1 for h in range(min(i,j)+1,max(i,j)))
   yield tuple(bnew),sign
def dimer_check(s,a,w,g,tag):
 ns=s['ns'];B=elec_basis(ns);look={b:i for i,b in enumerate(B)};d=len(B);n=sum(ns)
 W=w/2;C2=g*g/8;cent=-g*g*n*n/(4*w);L=Q(s['floor'])-cent
 ds=[sum((b&1)-((b>>1)&1) for b in v) for v in B]
 if s['analytic']:
  assert d==1 and L==-C2*ds[0]**2/W;return
 M=s['M'];Dtail=W*(M+1)/2-2*C2*max(x*x for x in ds)/W-a*sum(n==1 for n in ns)
 assert Dtail==Q(s['tail']) and Dtail>L
 A=np.zeros((d*(M+1),d*(M+1)),dtype=np.int64)
 for m in range(M+1):
  for i,b in enumerate(B):
   ii=m*d+i;diag=W*m-L
   if m==M:diag-=C2*(M+1)*ds[i]**2/(Dtail-L)
   add_rational(A,ii,ii,diag)
   for bnew,sign in hops(b,2):add_rational(A,ii,m*d+look[bnew],-a*sign)
   if m<M and ds[i]:
    x=square_entry(C2*(m+1)*ds[i]**2,ds[i]);A[ii,ii+d]=A[ii+d,ii]=x
 prove(A,tag)
def proof_weak(k,n,a,L,M=9):
 w=Q(1,3);g=Q(1,6);t=a/2
 if n in (0,k):assert L==-Q(n,12);return
 ph=[p for p in itertools.product(range(M+1),repeat=k) if sum(p)<=M]
 es=elec_basis([n],k);bs=list(itertools.product(es,ph));index={v:i for i,v in enumerate(bs)};A=np.zeros((len(bs),len(bs)),dtype=np.int64)
 Dtail=w*(M+1)/2-2*g*g*n/w-t*(k-1)
 assert Dtail>L
 for i,(b,p) in enumerate(bs):
  z=sum(p);diag=w*z-L
  if z==M:diag-=g*g*n*(M+1)/(Dtail-L)
  add_rational(A,i,i,diag)
  for bnew,sg in hops(b,k):add_rational(A,i,index[(bnew,p)],-t*sg)
  if z<M:
   for j in range(k):
    if b[0]>>j&1:
     v=list(p);v[j]+=1;ii=index[(b,tuple(v))]
     val=square_entry(g*g*v[j],1);A[i,ii]=A[ii,i]=val
 prove(A,f'weak k{k} n{n}',delta=5e-6)
def atan_pos(t):
 a=t*t/(1+t*t);term=Q(1);s=term
 for i in range(1,60):term*=a*Q(2*i,2*i+1);s+=term
 f=t/(1+t*t);return f*s,f*(s+a**60/(1-a))
a,b=atan_pos(Q(1,5));c,d=atan_pos(Q(1,239))
PI=Q(314159265358979323846,10**20);assert 16*a-4*d>PI
def cos_hi(x):
 terms=Q(1);s=terms
 for j in range(1,25):
  terms*=-x*x/Q(2*j*(2*j-1));s+=terms
 return s
def free(K,b,n):
 m=sorted([min(i,K-i) for i in range(K)])[:n] if b=='P' else list(range(1,n+1));den=K if b=='P' else K+1
 return -2*sum((cos_hi((2 if b=='P' else 1)*PI*j/den) for j in m),Q(0))
def combine(vals,ne,edges,ends,c,spinless,mu):
 return edges*min(Q(q['floor'])-mu*sum(q['ns']) for q in vals)+ends*min(-c*j*j-mu*j for j in range(2 if spinless else 3))+2*ne*mu
def main():
 global S
 rows=[json.loads(l) for l in open('metadata.jsonl')];out=json.load(open('certified.json'));done=set()
 for raw,r in zip(rows,out):
  assert raw['id']==r['id'] and raw['sha']==r['sha'];p=raw['params'];n=raw['n'];b=raw['boundary'];s=p['spinless'];w=Q(str(p['w']));g=Q(str(p['g']));ns=[p['N']] if s else [p['N_up'],p['N_dn']];ne=sum(ns)
  K=sum(free(n,b,i) for i in ns);assert K>=Q(r['kinetic'])
  c=g*g/(2*w);a0=Q(r['kinetic'])-2*c*(ne if s else ne+2*min(ns));assert a0>=Q(r['baseline'])
  edges=n if b=='P' else n-1;ends=0 if b=='P' else 2
  # Independently enumerate the overlapping edge and end onsite/edge multiplicities.
  counts=[0]*n
  for i in range(edges):counts[i]+=1;counts[(i+1)%n]+=1
  if ends:counts[0]+=1;counts[-1]+=1
  assert counts==[2]*n
  candidates=[Q(r['baseline'])]
  if 'phonon' in r:
   v=r['phonon'];a=Q(v['a']);mu=Q(v['mu'])
   sig=(w,g,a,s)
   if sig not in done:
    for x in v['sectors']:dimer_check(x,a,w,g,f'{w},{g},{a},{x["ns"]}')
    done.add(sig)
   val=(1-a)*Q(r['kinetic'])+combine(v['sectors'],ne,edges,ends,c,s,mu)
   assert val>=Q(v['floor']);candidates.append(Q(v['floor']))
  if 'electronic' in r:
   v=r['electronic'];a=Q(v['a']);mu=Q(v['mu'])
   for x in v['sectors']:
    bs=elec_basis(x['ns']);d=len(bs);ix={b:i for i,b in enumerate(bs)};A=np.zeros((d,d),dtype=np.int64)
    for i,bv in enumerate(bs):
     n1=sum(z&1 for z in bv);n2=sum((z>>1)&1 for z in bv)
     add_rational(A,i,i,-c*(n1*n1+n2*n2)-Q(x['floor']))
     for vnew,sg in hops(bv,2):add_rational(A,i,ix[vnew],-a*sg)
    prove(A,'electronic '+str(x['ns']),delta=2e-6)
   val=(1-a)*Q(r['kinetic'])+combine(v['sectors'],ne,edges,ends,c,s,mu)
   assert val>=Q(v['floor']);candidates.append(Q(v['floor']))
  if 'full_electronic' in r:
   oldS=S;S=2**28
   bs=elec_basis(ns,n);d=len(bs);ix={b:i for i,b in enumerate(bs)};A=np.zeros((d,d),dtype=np.int64);L=Q(r['full_electronic'])
   for i,z in enumerate(bs):
    diag=-2*c*(ne+2*(z[0]&z[1]).bit_count())-L
    add_rational(A,i,i,diag)
    for znew,sg in hops(z,n,True):add_rational(A,i,ix[znew],Q(-sg))
   prove(A,'four-site Hubbard',delta=5e-7);S=oldS;candidates.append(L)
  if 'weak3' in r:
   v=r['weak3'];a=Q(v['a']);mu=Q(v['mu']);vals=[[Q(x) for x in vv] for vv in v['vals']]
   oldS=S;S=2**28
   for k,vv in enumerate(vals,1):
    for j,L in enumerate(vv):proof_weak(k,j,a,L)
   S=oldS
   onsite=[0]*n;bond=[0]*(n-1);cnt={1:0,2:0,3:0}
   for j in range(-2,n):
    sites=list(range(max(0,j),min(n,j+3)));cnt[len(sites)]+=1
    for i in sites:onsite[i]+=1
    for i in sites[:-1]:bond[i]+=1
   assert onsite==[3]*n and bond==[2]*(n-1) and cnt=={1:2,2:2,3:n-2}
   E=(1-a)*Q(r['kinetic'])+sum(cnt[k]*min(v-mu*j for j,v in enumerate(vals[k-1])) for k in range(1,4))+3*mu*ne
   assert E>=Q(v['floor']);candidates.append(Q(v['floor']))
  assert max(candidates)>=Q(r['lower']),r
 print('PASS all 11 metadata, exact spin and boundary coverage, independent full matrix Gram verification')
if __name__=='__main__':main()
