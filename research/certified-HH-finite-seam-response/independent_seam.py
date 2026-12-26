import json,base64,zlib,struct,hashlib,sys
from itertools import product,combinations
from math import factorial,comb
from fractions import Fraction as Q
def P(L,K):
 if L==0:
  yield ()
 else:
  for a in range(K+1):
   for tail in P(L-1,K-a): yield (a,)+tail
def car(mask,i,j):
 assert mask>>j&1 and not mask>>i&1
 n=mask^(1<<j)
 return n^(1<<i),(-1)**((mask% (1<<j)).bit_count()+(n%(1<<i)).bit_count())
def disp(p,q,s):
 # unnormalized polynomial contraction: recurrence in ket quantum number, scaled by 5^(p+q)
 if q==0:return (4*s)**p
 return (25*p*disp(p-1,q-1,s) if p else 0)-4*s*disp(p,q-1,s)
def up(x): return Q(-((-x.numerator*10**12)//x.denominator),10**12)
def block(obj,expected):
 L,K=obj['L'],obj['K']; raw=zlib.decompress(base64.b64decode(obj['armor']));assert hashlib.sha256(raw).hexdigest()==obj['sha'];co=struct.unpack('<'+'i'*obj['n'],raw)
 ps=list(P(L,K));idx={p:i for i,p in enumerate(ps)};n=len(ps);w=[__import__('math').prod(factorial(x) for x in p)for p in ps];ph=list(map(sum,ps))
 es=[sum(1<<(2*i)for i in a)+sum(1<<(2*j+1)for j in b)for a in combinations(range(L),L//2)for b in combinations(range(L),L//2)]
 # spin-major to site-major fermion permutation
 esigns=[(-1)**sum(1 for j in range(L)for i in range(j+1,L)if (e>>(2*i)&1)and(e>>(2*j+1)&1)) for e in es]
 norm=sum(v*v*w[j%n]for j,v in enumerate(co));assert str(norm)==expected['norm']
 D={(p,q,s):disp(p,q,s)for p in range(K+1)for q in range(K+1)for s in (-1,1)}
 # independently encode both directions and old coherent offsets
 trans={}
 for a in range(L-1):
  b=a+1
  for sg in (-1,1):
   T=[]
   for j,p in enumerate(ps):
    for x in range(K+1):
     for y in range(K+1-x):
      z=list(p);z[a]=x;z[b]=y;z=tuple(z)
      if z not in idx:continue
      f=D[x,p[a],sg]*D[y,p[b],-sg]*__import__('math').prod(factorial(p[k])for k in range(L)if k not in(a,b))*5**(2*K-x-y-p[a]-p[b])
      if f:T.append((j,idx[z],f))
   trans[a,sg]=T
 for row in expected['charged']:
  site,spin,de=row['site'],row['spin'],row['delta'];orb=2*site+spin;M={}
  for i,e in enumerate(es):
   if e>>orb&1 != (de==-1):continue
   M[e^(1<<orb)]=(i,esigns[i]*(-1)**(e%(1<<orb)).bit_count(),e)
  zn=di=li=ho=cnt=0
  for e,(i,sg,old) in M.items():
   a=[(old>>(2*j)&1)+(old>>(2*j+1)&1)for j in range(L)]
   b=[(e>>(2*j)&1)+(e>>(2*j+1)&1)for j in range(L)]
   for j,p in enumerate(ps):
    v=co[i*n+j];z=v*v*w[j];zn+=z
    # use completed square form in old coordinate: -16 new^2 +16 delta^2
    di+=z*(5*sum(x==2 for x in b)-16*sum(x*x for x in b)+16+25*ph[j])
    t=list(p);t[site]+=1;t=tuple(t)
    if t in idx:li+=40*de*v*co[i*n+idx[t]]*w[j]*(p[site]+1)
   for a in range(L-1):
    for sp in (0,1):
     for dr in (-1,1):
      iorb,jorb=2*a+sp,2*(a+1)+sp
      if dr<0:iorb,jorb=jorb,iorb
      if e>>jorb&1 and not e>>iorb&1:
       f,s=car(e,iorb,jorb)
       if f not in M:continue
       z,sz,_=M[f]
       ho+=s*sg*sz*sum(co[i*n+j]*co[z*n+k]*v for j,k,v in trans[a,dr]);cnt+=len(trans[a,dr])
  assert (zn,di+li,li,ho,cnt)==(int(row['norm_ch']),int(row['diag5']),int(row['linear5']),2*int(row['hop_scaled']),2*row['terms']), (L,row,zn,di+li,li,ho,cnt)
  # alternating series independently bounds exp(-16/25)
  t=Q(1);S=t
  for i in range(1,75):t*=Q(-16,25)/i;S+=t
  Elo=Q(di+li,5*norm)-Q(ho,5**(2*K)*norm)*S
  Ehi=Elo-Q(ho,5**(2*K)*norm)*t*Q(-16,25)/75
  assert Q(row['energy_lower'])<=min(Elo,Ehi)<=max(Elo,Ehi)<=Q(row['energy_upper'])
 print('local independent all eight charge states L=',L,'PASS',flush=True)
def main(data):
 rows=data['rows'];old={b['L']:Q(b['upper_total'])for b in data['old']['blocks']}
 for obj,exp in zip(data['witness'],rows['blocks']):block(obj,exp)
 for row in rows['pairs']:
  a,b=row['L1'],row['L2'];A=next(x for x in rows['blocks']if x['L']==a);B=next(x for x in rows['blocks']if x['L']==b)
  X={(x['site'],x['spin'],x['delta']):x for x in A['charged']};Y={(x['site'],x['spin'],x['delta']):x for x in B['charged']}
  kk=lo=hi=Q(0)
  for s,d in product((0,1),(-1,1)):
   x,y=X[a-1,s,d],Y[0,s,-d];wx,wy=Q(x['weight']),Q(y['weight']);kk+=wx*wy;lo+=Q(x['energy_lower'])*wy+Q(y['energy_lower'])*wx;hi+=Q(x['energy_upper'])*wy+Q(y['energy_upper'])*wx
  ep=Q(row['epsilon']);e=(old[a]+old[b]-2*ep*kk+ep*ep*hi)/(1+ep*ep*kk)
  assert (kk,lo,hi,e)==tuple(Q(row[k])for k in ('K2','E2lo','E2hi','upper_total'))
  assert all(e<=(old[a]+old[b]-2*t*kk+t*t*hi)/(1+t*t*kk)for t in (Q(j,10000)for j in range(2001)))
 for L,blocks,ap in [(32,[6,6,6,6,6,2],False),(32,[6,6,6,6,6,2],True),(504,[6]*84,True)]:
  # label intra-original, selected and between paired
  label=[];outer=[];s=0
  for j,b in enumerate(blocks):label.extend([j]*b);s+=b
  assert s==L and sum(b//2 for b in blocks)==L//2
  counts=[0,0,0]
  for i,j in [(i,i+1)for i in range(L-1)]+([(L-1,0)]if ap else []):
   a,b=label[i],label[j];counts[0 if a==b else 1 if a//2==b//2 else 2]+=1
  assert counts==([26,3,2+ap]if L==32 else [420,42,42]);print('geometry',L,ap,counts)
  u=up((2*Q(rows['pairs'][0]['upper_total'])+Q(rows['pairs'][1]['upper_total']))/32)if L==32 else up(Q(rows['pairs'][0]['upper_total'])/12)
  assert u==Q(rows['AP32_O32' if L==32 else 'AP504'])
 print('PASS all exact pair ratios, directions and literal tiling')
if __name__=='__main__':main(json.loads(''.join(iter(lambda:sys.stdin.readline().strip(),'END'))))
