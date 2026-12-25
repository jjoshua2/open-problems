from pathlib import Path
import numpy as np,json
src=Path("parts.py").read_text().split("G=dprod(B,B);")[0];exec(src)
# Independently gather Paulis and H via 2Swap-I; no CSR matvec in alternate.
S=np.arange(1<<16,dtype=np.int64)
def apply_alt(X,i,a):
 bit=(S>>i)&1;f=(1-2*bit)[:,None] if X.ndim==2 else (1-2*bit)
 if a==0:return X[S^(1<<i)]
 if a==1:return f*X[S^(1<<i)]
 return f*X
B_alt=np.column_stack([q]+[apply_alt(q,i,a) for a in range(3) for i in range(16)])
assert np.array_equal(B,B_alt)
def gatherH(edges):
 R=-len(edges)*B_alt.copy()
 for i,j in edges:
  z=((S>>i)^(S>>j))&1
  R+=2*B_alt[S^(z*((1<<i)|(1<<j)))]
 return R
H1=gatherH(list(B1));H2=gatherH(list(B2));assert np.array_equal(H1,K1@B) and np.array_equal(H2,K2@B)

def alt_dot(A,C):
 # Signed limb split into 2^15 digits; each individual product sum checked with integer Cauchy.
 base=1<<15
 a0=A%base;a1=A//base;c0=C%base;c1=C//base
 def dd(X,Y):
  xmax=int(np.max(abs(X)));ymax=int(np.max(abs(Y)));assert xmax*ymax*len(X)<2**53
  R=X.T.astype(float)@Y.astype(float);assert np.array_equal(R,np.rint(R));return R.astype(np.int64)
 D00=dd(a0,c0);D01=dd(a0,c1);D10=dd(a1,c0);D11=dd(a1,c1)
 assert all(int(np.max(abs(v)))*w<2**61 for v,w in [(D00,1),(D01,base),(D10,base),(D11,base*base)])
 return D00+base*(D01+D10)+base*base*D11
G0=alt_dot(B_alt,B_alt); hs0=[alt_dot(B_alt,H1),alt_dot(B_alt,H2)]
P0=[[alt_dot(B_alt,apply_alt(B_alt,i,a)) for i in range(16)] for a in range(3)]
def lift(A,b):return A[T[:,b,None],T[None,:,b]]
gg=[lift(G0,b) for b in range(4)]
# ordered index pairs, do not use author symmetric upper triangular sum.
def exact_full(mats):
 mask=np.logical_and.reduce([a!=0 for a in mats])
 ii,jj=np.nonzero(mask);return sum(int(weights[i])*int(weights[j])*int(mats[0][i,j])*int(mats[1][i,j])*int(mats[2][i,j])*int(mats[3][i,j]) for i,j in zip(ii,jj))
Norm2=exact_full(gg);assert Norm2>0
out={}
for typ in [1,2]:
 A=hs0[typ-1]
 E0=sum(exact_full([lift(A,b) if b==i else gg[b] for b in range(4)]) for i in range(4));E1=0
 for b,c,i,j,d in V:
  if d!=typ:continue
  for a in range(3):
   mats=[lift(P0[a][i],b) if k==b else lift(P0[a][j],c) if k==c else gg[k] for k in range(4)]
   E1+=(-1 if a==1 else 1)*exact_full(mats)
 out[str(typ)]=str(F(E0+E1,4*64*Norm2))
print("alternate destination-gather / signed limbs / full ordered exact",out)
assert out==json.loads(Path("parts.json").read_text())
print("PASS independent exact NN/NNN split")
