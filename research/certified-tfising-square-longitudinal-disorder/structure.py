from fractions import Fraction as F
import numpy as np,json,sys
R=json.load(sys.stdin)
D=10**6;scale=10**12
def ceil(x):return -((-x.numerator)//x.denominator)
for r in R:
 h=F(r['h'])
 if h not in [F(7,2),F(4)]:continue
 cc=max(F(r['chi'][i][1]) for i in [0,2,6,8]);ce=max(F(r['chi'][i][1]) for i in [1,3,5,7])
 a=ceil(cc*D);b=ceil(ce*D);assert 8*a+4*b<D
 K=[(x,y,a) for x,y in [(2,1),(2,-1),(-2,1),(-2,-1),(1,2),(-1,2),(1,-2),(-1,-2)]]+[(2,0,b),(-2,0,b),(0,2,b),(0,-2,b)]
 # exact integer upper recurrence: values outside rectangle held 1; inside |x|,|y|<=1 trivial1.
 # no overflow: sum weights <D, each value≤scale, D*scale+ D<2^63
 M=64;V=np.full((2*M+1,2*M+1),scale,dtype=np.int64)
 for k in range(240):
  X=sum((w*V[2+dx:2*M-1+dx,2+dy:2*M-1+dy] for dx,dy,w in K),np.zeros((2*M-3,2*M-3),dtype=np.int64))
  W=(X+D-1)//D
  W[M-3:M,M-3:M]=scale # center coordinates M-1..M+1 in original, subtract2
  V[2:-2,2:-2]=np.minimum(V[2:-2,2:-2],W)
 for L in [4,11,12,21]:
  n=L*L
  C=sum((L-abs(x))*(L-abs(y))*int(V[M+x,M+y]) for x in range(1-L,L) for y in range(1-L,L))
  val=F(C,scale*n*n)
  print(json.dumps(dict(h=str(h),L=L,cap=str(val),float=float(val),a=a,b=b,q=str(F(8*a+4*b,D)),iterations=240,M=M)))
