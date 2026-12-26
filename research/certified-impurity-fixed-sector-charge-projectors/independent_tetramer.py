from independent import author_data,addword,mat,chol,spectral,F,np,math
import sys
P=[
((0,4,5),1000034,12,-225361,225325,291170,233766,233744),
((0,3,5),2054094,0,-1572541,0,500416,313243,12684),
((0,3,4),858898,0,-547479,167086,537947,255223,196063),
((2,7,4),3977599,-19335,3033585,-1599,119238,394212,27668)]
TRI=[
(0,4,997396,65459,-18498,260005,129853),
(0,3,2060434,0,-1572574,500415,313243),
(0,3,939608,700,-80063,537302,147777),
(2,7,3975653,-9867,3043869,119181,394210)]
def tet(U,mu,b,t):
 # independently chosen eight-mode order: b2up,dn,b1dn,b3up,up,b3dn,b1up,b2dn.
 up=(4,6,0,3);dn=(1,2,7,5)
 A=mat(256)
 for m in range(256):
  u=[m>>p&1 for p in up];d=[m>>p&1 for p in dn]
  A[m][m]=-mu*(u[0]+d[0])+sum(w*(u[i]+d[i])for i,w in enumerate(b,1))+U*u[0]*d[0]
 for spin in (up,dn):
  for i,w in enumerate(t,1):
   addword(A,[(spin[0],True),(spin[i],False)],w)
   addword(A,[(spin[i],True),(spin[0],False)],w)
 assert A==list(map(list,zip(*A)))
 S={}
 for m in range(256):
  c=tuple(sum(m>>p&1 for p in g)for g in (up,dn));S.setdefault(c,[]).append(m)
 assert len(S)==25 and max(map(len,S.values()))==36 and sum(map(len,S.values()))==256
 assert all(A[i][j]==0 for G in S.values()for i in G for j in range(256)if j not in G)
 E=[]
 for G in S.values():
  B=[[A[i][j]for j in reversed(G)]for i in reversed(G)]
  l=F(math.floor(np.linalg.eigvalsh(np.array(B,float))[0]*10**9)-2,10**9)
  assert chol(B,l)==len(G);E.append(l)
 return min(E)
def split(q,N,I,mu,b,t):
 assert len(set(I))==3 and all(0<=i<len(q['spins'][s][1])for i in I for s in ['up','dn'])
 L=tet(F(q['U']),mu,b,t);B=[]
 shifts=dict(zip(I,zip(b,t)))
 for s in ['up','dn']:
  e0,raw=q['spins'][s];assert all(w==0 for e,v,w in raw)
  A=F(e0)+mu;assert A-mu==F(e0)
  bath=[]
  for i,(e,v,w)in enumerate(raw):
   di,dv=shifts.get(i,(F(0),F(0)));p=F(e)-di;h=F(v)-dv
   assert p+di==F(e)and h+dv==F(v);bath.append((p,[h]))
  B.append(spectral([[A]],bath,10**9,True))
 return L+sum(min(F(0),l)for b in B for l in b),L+sum(sum(b[:n])for b,n in zip(B,N)),L
def main(S):
 ex=['-10.639742733','-23.414368724','-13.941069941','-34.673122040']
 ox=['-10.693811664','-23.419979935','-13.988783297','-34.676715119']
 for q,N,p,o,e,old in zip(S,[(5,5),(5,5),(4,4),(6,5)],P,TRI,ex,ox):
  I,*v=p;v=[F(x,10**6)for x in v];r=split(q,N,I,v[0],v[1:4],v[4:])
  i,j,*v=o;v=[F(x,10**6)for x in v];k=next(k for k in range(len(q['spins']['up'][1]))if k not in [i,j]);control=split(q,N,(i,j,k),v[0],v[1:3]+[F(0)],v[3:]+[F(0)])
  assert r[0]==F(e) and control[0]==F(old) and r[0]>control[0] and r[1]>control[1]
  print(q['name'],'local',r[2],'grand',r[0],'fixed',r[1],'zero-third',control[:2],'gain',r[0]-control[0])
if __name__=='__main__':main(author_data(open(sys.argv[1]).read()))
