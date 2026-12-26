import json,sys,itertools,math
from fractions import Fraction as F
W=json.loads(sys.argv[1]);six=json.loads(sys.argv[2]);eight=json.loads(sys.argv[3]);pressure=json.loads(sys.argv[4])
rlo=F(14142135623730950488,10**19);rhi=rlo+F(1,10**19);assert rlo*rlo<2<rhi*rhi
coeff={6:[(0,0),(1,0),(2,0),(3,0),(4,0)],8:[(0,0),(2,-1),(0,1),(2,0),(0,2),(2,1),(4,0)]}
def bounds(a,b):return a+b*(rlo if b>=0 else rhi),a+b*(rhi if b>=0 else rlo)
def groups(L,N):
 if L==6:
  c=[(2,0),(1,0),(-1,0),(-2,0),(-1,0),(1,0)]
 else:c=[(2,0),(0,1),(0,0),(0,-1),(-2,0),(0,-1),(0,0),(0,1)]
 co=coeff[L];cnt={x:0 for x in co}
 for x,y in itertools.product(range(L),repeat=2):
  if (x,y)>=((x+L//2)%L,(y+L//2)%L):continue
  a,b=-(c[x][0]+c[y][0]),-(c[x][1]+c[y][1]);lo,hi=bounds(a,b)
  if hi<0:a,b=-a,-b
  assert (a,b) in cnt;cnt[a,b]+=1
 ns=[cnt[x]for x in co];assert ns==([5,4,4,4,1] if L==6 else [7,4,8,4,4,4,1])
 D=[]
 for n in itertools.product(*(range(x+1)for x in ns)):
  if sum(n)!=N:continue
  for p0 in itertools.product(*(range(x+1)if i else (0,)for i,x in enumerate(n))):
   a0=[x-y for x,y in zip(n,p0)]
   if L==6:
    # exact 13 negative occupations K0=-28.
    dc=(28+sum((p-m)*x for p,m,x in zip(p0,a0,range(5))),0)
   else:
    # All 32 pairs singly occupied: K0=-28-16sqrt2 and deficit twice positive magnitudes.
    dc=tuple(2*sum(p*x[z]for p,x in zip(p0,co))for z in (0,1))
   dl,dh=bounds(*dc);assert dl>=0
   D.append((tuple(a0),tuple(p0),dl))
 assert len(D)==(7182 if L==6 else 11250)
 return D
def cert(L,N):
 G=groups(L,N);out=[]
 for row in W[str(L)]:
  w=list(map(lambda n:F(n,1000),row['w']));b=F(row['slope'],1000);assert len(w)==len(coeff[L]) and all(x>0 for x in w) and b>=0 and w[0]==1
  ws=w+[1/x for x in w];m=math.lcm(*(x.denominator for x in ws));X=[int(m*x)for x in ws];sq=[x*x for x in X]
  # compute exact max row excess; common integer scale for denominator m² and D.
  dd=math.lcm(*(D.denominator for _,_,D in G));den=math.lcm(m*m,dd*b.denominator)
  sf=den//(m*m);bf=den//(dd*b.denominator)*b.numerator
  A=None;arg=None
  for a,p,D in G:
   occ=a+p
   z=sum(n*x for n,x in zip(occ,X));z2=sum(n*x for n,x in zip(occ,sq));Y=N*m*m+z*z-z2
   ex=Y*sf-bf*int(D*dd)
   if A is None or ex>A:A=ex;arg=(a,p,D)
  A=F(A,den);assert A>=0
  out.append(dict(w=row['w'],slope=str(b),intercept=str(A),maximizer=[list(arg[0]),list(arg[1]),str(arg[2])]))
 print('certified',L,len(out),'all grouped rows',len(G),flush=True)
 return out
def density6(C):
 # max D for each |I|, exact periodic row DP.
 p=[(F(i*i*4,36*36),F(D,36))for i,D in [(1,19),(3,17),(5,16),(7,12),(9,8),(11,4),(13,0)]]
 slopes={F(0)}
 for (a,x),(b,y) in itertools.combinations(p,2):
  if x!=y:
   k=(a-b)/(y-x)
   if k>=0:slopes.add(k)
 return min(max(a+k*x for a,x in p)-k*C for k in slopes)
def ceil(x):return F((x*10**12).__ceil__(),10**12)
certs={6:cert(6,13),8:cert(8,32)}
res=[]
for L,N,B in [(6,13,six),(8,32,eight)]:
 for row in B:
  V,T=F(row['V']),F(row['T']);D=F(row['Kdeficit'])
  C=F(row['Cmin']) if L==8 else F(row['Cmin'])
  # density-only diagonal upper, independent of noncommuting row norm.
  dens=density6(C) if L==6 else 1-F(9,8)*C
  univ=F(4*N*N,L**4)
  pri=univ
  if L==8:
   for p0 in pressure:
    if p0['d']==2 and p0['mode']=='Q'and F(p0['V'])==V and F(p0['T'])==T:pri=min(pri,F(p0['M2']['hi']))
  baseline=min(dens,pri,univ)
  dual=min((F(4,L**4)*(F(w['intercept'])+F(w['slope'])*D),i)for i,w in enumerate(certs[L]))
  sel=min(baseline,dual[0]);assert sel>=0
  res.append(dict(L=L,V=str(V),T=str(T),Kdeficit=str(D),Cmin=str(C),density=str(ceil(dens)),prior=str(ceil(pri)),row_dual=str(ceil(dual[0])),selected=str(ceil(sel)),witness=dual[1],strict=ceil(sel)<ceil(baseline)))
  if T in (0,F('.05'),F('.1')):print('row',L,V,T,float(baseline),float(sel),dual[1],flush=True)
print('CERTS',json.dumps(certs,separators=(',',':')))
print('ROWS',json.dumps(res,separators=(',',':')))
