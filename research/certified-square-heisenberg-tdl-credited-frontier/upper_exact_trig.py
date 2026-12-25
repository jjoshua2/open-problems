"""Replay credited #360578 with exact Taylor trig rounding instead of mpmath hypothesis."""
from fractions import Fraction as F
import pathlib,importlib.util,hashlib,json,math
P=pathlib.Path(__file__).resolve().parent
D=P/'external/360578'
info=json.load(open(D/'provenance.json'))
for r in info['files']:
 b=(D/r['path'].split('/')[-1]).read_bytes();assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==r['sha']
spec=importlib.util.spec_from_file_location('credited',D/'run.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
count=0;maxabs=F(0);maxerr=F(0)
def trig(x,sine):
 global maxabs,maxerr
 x=F(x);maxabs=max(maxabs,abs(x));assert abs(x)<=4
 n=1 if sine else 0;t=x if sine else F(1);v=t
 for k in range(1,51):
  t=-t*x*x/((n+1)*(n+2));v+=t;n+=2
 e=abs(x)**(n+1)/math.factorial(n+1)
 a,b=float(v-e),float(v+e);assert a==b
 c=F(a);lo=F(math.nextafter(a,-math.inf));hi=F(math.nextafter(a,math.inf))
 assert (lo+c)/2<=v-e<=v+e<=(c+hi)/2
 if a:maxerr=max(maxerr,max(abs(v-e-c),abs(v+e-c))/abs(c))
 return a
def phase(S,i,j,k):
 global count
 key=(S.J(i,j),k)
 if key not in S.memo:
  t=F(float(key[0]))*int(k);S.memo[key]=complex(trig(t,False),-trig(t,True));count+=1
 return S.memo[key]
m.Couplings.phase=phase
m.main()
print('TRIG CERT',count,str(maxabs),float(maxerr),flush=True)
