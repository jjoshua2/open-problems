import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from fractions import Fraction as F
import numpy as np,itertools,json
from math import lcm
expected=json.loads("{\n  \"1\": {\n    \"blocks\": {\n      \"(1, 0)\": \"-1\",\n      \"(1, 1)\": \"-12801/12800\",\n      \"(1, 2)\": \"-5000383/4000000\",\n      \"(2, 0)\": \"-559017/250000\",\n      \"(2, 1)\": \"-90662081/40000000\",\n      \"(2, 2)\": \"-50281719/20000000\",\n      \"(3, 0)\": \"-34939593/10000000\",\n      \"(3, 1)\": \"-142054449/40000000\",\n      \"(3, 2)\": \"-75636077/20000000\",\n      \"(4, 0)\": \"-9517541/2000000\",\n      \"(4, 1)\": \"-193351957/40000000\",\n      \"(4, 2)\": \"-101026851/20000000\",\n      \"(5, 0)\": \"-30133371/5000000\",\n      \"(5, 1)\": \"-244555793/40000000\",\n      \"(5, 2)\": \"-5057491/800000\",\n      \"(6, 0)\": \"-72962299/10000000\",\n      \"(6, 1)\": \"-295689797/40000000\",\n      \"(6, 2)\": \"-151860489/20000000\"\n    },\n    \"TDL\": [\n      \"-5000383/4000000\",\n      \"-50281719/40000000\",\n      \"-75636077/60000000\",\n      \"-101026851/80000000\",\n      \"-5057491/4000000\",\n      \"-50620163/40000000\"\n    ],\n    \"(10, False)\": [\n      \"-48003689/4000000\",\n      \"-120753619/10000000\",\n      \"-242692441/20000000\",\n      \"-60908419/5000000\",\n      \"-244555793/20000000\",\n      \"-244555793/20000000\"\n    ],\n    \"(200, False)\": [\n      \"-998076459/4000000\",\n      \"-5018270543/20000000\",\n      \"-629130637/2500000\",\n      \"-1008528161/4000000\",\n      \"-5049172243/20000000\",\n      \"-202145867/800000\"\n    ],\n    \"(10, True)\": [\n      \"-5000383/400000\",\n      \"-50281719/4000000\",\n      \"-125955073/10000000\",\n      \"-252335421/20000000\",\n      \"-5057491/400000\",\n      \"-12644367/1000000\"\n    ],\n    \"(32, True)\": [\n      \"-5000383/125000\",\n      \"-50281719/1250000\",\n      \"-806642489/20000000\",\n      \"-101026851/2500000\",\n      \"-808905369/20000000\",\n      \"-202396041/5000000\"\n    ]\n  },\n  \"2\": {\n    \"blocks\": {\n      \"(1, 0)\": \"-2\",\n      \"(1, 1)\": \"-25601/12800\",\n      \"(1, 2)\": \"-12801/6400\",\n      \"(2, 0)\": \"-41231057/10000000\",\n      \"(2, 1)\": \"-164927353/40000000\",\n      \"(2, 2)\": \"-82465239/20000000\",\n      \"(3, 0)\": \"-62497709/10000000\",\n      \"(3, 1)\": \"-249993961/40000000\",\n      \"(3, 2)\": \"-124998543/20000000\",\n      \"(4, 0)\": \"-83767987/10000000\",\n      \"(4, 1)\": \"-335075073/40000000\",\n      \"(4, 2)\": \"-167539099/20000000\",\n      \"(5, 0)\": \"-52519387/5000000\",\n      \"(5, 1)\": \"-420158221/40000000\",\n      \"(5, 2)\": \"-210080673/20000000\",\n      \"(6, 0)\": \"-126309643/10000000\",\n      \"(6, 1)\": \"-505241697/40000000\",\n      \"(6, 2)\": \"-252622411/20000000\"\n    },\n    \"TDL\": [\n      \"-12801/6400\",\n      \"-82465239/40000000\",\n      \"-41666181/20000000\",\n      \"-167539099/80000000\",\n      \"-210080673/100000000\",\n      \"-252622411/120000000\"\n    ],\n    \"(8, True)\": [\n      \"-12801/800\",\n      \"-82465239/5000000\",\n      \"-13298493/800000\",\n      \"-167539099/10000000\",\n      \"-20942451/1250000\",\n      \"-6701753/400000\"\n    ]\n  },\n  \"1/2\": {\n    \"blocks\": {\n      \"(1, 0)\": \"-1/2\",\n      \"(1, 1)\": \"-25001917/40000000\",\n      \"(1, 2)\": \"-21252271/20000000\",\n      \"(2, 0)\": \"-1767767/1250000\",\n      \"(2, 1)\": \"-67601853/40000000\",\n      \"(2, 2)\": \"-42520779/20000000\",\n      \"(3, 0)\": \"-600803/250000\",\n      \"(3, 1)\": \"-110178441/40000000\",\n      \"(3, 2)\": \"-63791299/20000000\",\n      \"(4, 0)\": \"-17135171/5000000\",\n      \"(4, 1)\": \"-30545917/8000000\",\n      \"(4, 2)\": \"-85062133/20000000\"\n    },\n    \"TDL\": [\n      \"-21252271/20000000\",\n      \"-42520779/40000000\",\n      \"-63791299/60000000\",\n      \"-85062133/80000000\"\n    ],\n    \"(8, True)\": [\n      \"-21252271/2500000\",\n      \"-42520779/5000000\",\n      \"-170103377/20000000\",\n      \"-85062133/10000000\"\n    ],\n    \"(32, True)\": [\n      \"-21252271/625000\",\n      \"-42520779/1250000\",\n      \"-680433769/20000000\",\n      \"-85062133/2500000\"\n    ]\n  }\n}\n")
def block(h,n,z):
 # All signed field grid corners; no symmetry reduction.
 g=40;q=lcm(g,h.denominator);S=1<<n
 words=range(S);v=np.array([[1 if s&(1<<(n-1-i)) else -1 for i in range(n)]for s in words],dtype=np.int64)
 bond=-np.sum(v[:,:-1]*v[:,1:],axis=1)*q
 flip=np.array([[s^(1<<(n-1-i))for i in range(n)]for s in words])
 H=np.zeros((S,S),float)
 for i in words:H[i,flip[i]]=float(-h*q)
 fields=([(0,0)]if z==0 else [(a,0)for a in range(-g,g+1)] if z==1 else list(itertools.product(range(-g,g+1),repeat=2)))
 lower=None
 for start in range(0,len(fields),96):
  f=fields[start:start+96];ds=np.array([bond-q//g*(a*v[:,0]+b*v[:,-1])for a,b in f])
  A=np.repeat(H[None],len(f),axis=0);ix=np.arange(S);A[:,ix,ix]=ds;V=np.linalg.eigh(A)[1][:,:,0]
  qq=np.maximum(1,np.rint(abs(V)/abs(V).max(axis=1)[:,None]*10**11)).astype(np.int64)
  # Exact Python arbitrary integer row ratios; independent proposal precision.
  for (a,b),d,r in zip(f,ds,qq):
   y=min(((int(d[i])*int(r[i])-int(h*q)*sum(int(r[j])for j in flip[i]))*10**7)//(q*int(r[i])) for i in words)
   x=F(y,10**7)+F(a*a+b*b,2*g*g)
   if lower is None or x<lower:lower=x
 return lower-F(z,8*g*g)
def dp(N,k,P,tab):
 # Track last segment with direct min-plus sequence, first-boundary and last-boundary handling.
 if not P and N<=k:return tab[N,0]
 C=[None]*(N+1);C[0]=F(0)
 for i in range(1,N+1):
  now=[]
  for n in range(1,min(k,i)+1):
   if C[i-n] is None:continue
   ext=2 if P else int(i-n>0)+int(i<N)
   now.append(C[i-n]+tab[n,ext])
  C[i]=min(now)
 return C[N]
out={}
for h,k in [(F(1),6),(F(1,2),4),(F(2),6)]:
 e=expected[str(h)];tab={};nrows=0
 for n in range(1,k+1):
  for z in (0,1,2):
   a=block(h,n,z);b=F(e['blocks'][str((n,z))]);assert a>=b,(h,n,z,a,b);tab[n,z]=a;nrows+=1
  print('full signed field grid lower',h,n,[str(tab[n,z])for z in (0,1,2)],flush=True)
 r={'blocks':{str(z):str(v)for z,v in tab.items()}}
 for key,vs in e.items():
  if key=='blocks':continue
  if key=='TDL':v=[min(tab[n,2]/n for n in range(1,i+1))for i in range(1,k+1)]
  else:
   import ast
   N,P=ast.literal_eval(key);v=[dp(N,i,P,tab)for i in range(1,k+1)]
  assert all(a>=F(b)for a,b in zip(v,vs)),(h,key,v,vs)
  r[key]=list(map(str,v))
 out[str(h)]=r
 print('PASS',h,nrows,'full signed block classes',flush=True)
print('FINAL_JSON',json.dumps(out,separators=(',',':')))
