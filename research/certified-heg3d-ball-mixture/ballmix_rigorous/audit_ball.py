"""Independent exact rational entire-series checks of ball transform and derivative."""
from fractions import Fraction as Q
# Load only interval primitives and ball/eta definitions (not integration).
ns={'__name__':'audit'};exec(open('verify.py').read().split('i=np.arange(2*nT+1);')[0],ns)
cast,V,ball=ns['cast'],ns['V'],ns['ball']
def ref(x):
 # Direct exact entire series, 160 terms (tail monotonically decreasing for x<=25).
 term=Q(1);acc=term;z=x*x
 for j in range(1,161):
  term=term*z/Q(2*j*(2*j+3));acc+=(-1)**j*term
 rem=term*z/Q(322*325);lo=acc-rem;hi=acc
 t=x/5;d=-t
 for j in range(2,161):
  t=t*z/Q(2*(j-1)*(2*j+3));d+=(-1)**j*t
 remd=t*z/Q(2*160*325)
 return lo,hi,d-remd,d
xs=sorted(set([Q(i,8) for i in range(201)]+[Q('1.099999'),Q('1.1'),Q('1.100001'),Q('0.0000001')]))
for x in xs:
 z=cast(x);p,d=ball(V([z.l],[z.h]),True);lo,hi,dl,dh=ref(x)
 assert Q.from_float(float(p.l[0]))<=lo<=hi<=Q.from_float(float(p.h[0])),('ball',x)
 assert Q.from_float(float(d.l[0]))<=dl<=dh<=Q.from_float(float(d.h[0])),('derivative',x)
print(len(xs),'exact rational ball and derivative interval comparisons passed')
