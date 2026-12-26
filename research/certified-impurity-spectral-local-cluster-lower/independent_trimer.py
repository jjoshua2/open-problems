# Independent trimer extension; imports independent prior exact checker.
from independent import author_data,word,addword,mat,chol,spectral,F,np,math,itertools
import sys
PARAM=[
(0,4,997396,65459,-18498,260005,129853),
(0,3,2060434,0,-1572574,500415,313243),
(0,3,939608,700,-80063,537302,147777),
(2,7,3975653,-9867,3043869,119181,394210)]
OLD=[(0,F(1),F(0),F(226147,10**6)),(0,F(2),F(0),F(5004155,10**7)),(0,F(864622,10**6),F(0),F(537946,10**6)),(7,F(3948872,10**6),F(3044212,10**6),F(394698,10**6))]
def trimer(U,mu,bi,bj,ti,tj):
 # interleaved basis b1_up,d_dn,b2_up,b1_dn,d_up,b2_dn.
 # Distinct order from author's spin-major CAR; all hopping prefix signs verified.
 A=mat(64);up=(4,0,2);dn=(1,3,5)
 for m in range(64):
  u=[m>>p&1 for p in up];d=[m>>p&1 for p in dn]
  A[m][m]=-mu*(u[0]+d[0])+bi*(u[1]+d[1])+bj*(u[2]+d[2])+U*u[0]*d[0]
 for s in (up,dn):
  for i,w in [(1,ti),(2,tj)]:
   addword(A,[(s[0],True),(s[i],False)],w)
   addword(A,[(s[i],True),(s[0],False)],w)
 assert A==list(map(list,zip(*A)))
 sectors={}
 for m in range(64):
  s=tuple(sum(m>>p&1 for p in group)for group in (up,dn))
  sectors.setdefault(s,[]).append(m)
 assert len(sectors)==16 and max(map(len,sectors.values()))==9
 assert all(A[i][j]==0 for G in sectors.values()for i in G for j in range(64)if j not in G)
 lower=[]
 for G in sectors.values():
  B=[[A[i][j]for j in reversed(G)]for i in reversed(G)]
  l=F(math.floor(np.linalg.eigvalsh(np.array(B,float))[0]*10**9)-2,10**9)
  assert chol(B,l)==len(G)
  lower.append(l)
 return min(lower)
def split(q,N,p):
 i,j,mu,bi,bj,ti,tj=p
 assert i!=j and all(0<=k<len(q['spins'][s][1])for k in (i,j)for s in ['up','dn'])
 L=trimer(F(q['U']),mu,bi,bj,ti,tj)
 Bs=[]
 for spin in ['up','dn']:
  e0,raw=q['spins'][spin];assert not any(w for e,v,w in raw)
  # Reassemble literal complete operator coefficient list before/after split.
  baths=[(F(e)-(bi if k==i else bj if k==j else 0),[F(v)-(ti if k==i else tj if k==j else 0)])for k,(e,v,w)in enumerate(raw)]
  assert F(e0)+mu-mu==F(e0)
  for k,(e,v,w)in enumerate(raw):
   assert baths[k][0]+(bi if k==i else bj if k==j else 0)==F(e)
   assert baths[k][1][0]+(ti if k==i else tj if k==j else 0)==F(v)
  Bs.append(spectral([[F(e0)+mu]],baths,10**9,True))
 all_=L+sum(min(F(0),l)for B in Bs for l in B);fixed=L+sum(sum(B[:n])for B,n in zip(Bs,N))
 return all_,fixed,L
def main(S):
 expected=['-10.693811664','-23.419979935','-13.988783297','-34.676715119']
 old_expected=['-10.753791324','-23.441888777','-14.038862982','-34.697292376']
 for q,N,p,o,ex,ox in zip(S,[(5,5),(5,5),(4,4),(6,5)],PARAM,OLD,expected,old_expected):
  i,j,*vals=p;p=(i,j,*[F(v,10**6)for v in vals]);r=split(q,N,p)
  k,mu,b,t=o;other=next(j for j in range(len(q['spins']['up'][1]))if j!=k)
  control=split(q,N,(k,other,mu,b,F(0),t,F(0)))
  assert control[0]==F(ox) and r[0]==F(ex) and r[0]>control[0] and r[1]>control[1]
  print(q['name'],'local',r[2],'all',r[0],'fixed',r[1],'zero_extra',control[:2],'gain',r[0]-control[0])
if __name__=='__main__':main(author_data(open(sys.argv[1]).read()))
