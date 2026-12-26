import json,base64,zlib,hashlib,struct,sys
from itertools import combinations
from math import comb,factorial
from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path
def comps(m,K):
 if m==1:
  for k in range(K+1):yield (k,)
 else:
  for k in range(K+1):
   for s in comps(m-1,K-k):yield (k,)+s
def expbounds(x):
 p=F(1);t=F(1)
 for j in range(1,40):t*=x/j;p+=t
 return 1/(p+t*x/40/(1-x/41)),1/p
def up(x):return F(-((-x.numerator*10**12)//x.denominator),10**12)
def hop_sign(e,i,j):
 assert (e>>j&1) and not (e>>i&1)
 f=e^(1<<j);s=(-1)**((e&((1<<j)-1)).bit_count()+(f&((1<<i)-1)).bit_count())
 return f^(1<<i),s
def Dint(p,q,s):
 # scaled <p_un|D(s*a)|q_un> by 5^(p+q), excluding Gaussian prefactor.
 return sum(comb(p,r)*comb(q,r)*factorial(r)*4**(p+q-2*r)*5**(2*r)*(-1)**((q-r)if s==1 else (p-r)) for r in range(min(p,q)+1))
def alternate_D(p,q,s):
 ans=F(0);a=F(s*4,5)
 for k in range(max(0,q-p),q+1):
  ans+=F(comb(q,k)*factorial(p),factorial(p-q+k))*(-a)**k*a**(p-q+k)
 ans*=5**(p+q);assert ans.denominator==1
 return int(ans)
def run(obj):
 L,K=obj['L'],obj['K'];raw=zlib.decompress(base64.b64decode(obj['armor']))
 assert hashlib.sha256(raw).hexdigest()==obj['sha']
 q=struct.unpack('<'+'i'*(len(raw)//4),raw);assert len(q)==obj['n']
 es=[sum(1<<i for i in x)+sum(1<<(L+j)for j in y) for x in combinations(range(L),L//2)for y in combinations(range(L),L//2)]
 ei={v:i for i,v in enumerate(es)}
 ps=list(comps(L,K));pid={p:i for i,p in enumerate(ps)}
 N=len(ps);assert len(q)==N*len(es)
 pf=[factorial(i)for i in range(K+1)];pp=[5**i for i in range(2*K+1)]
 W=[1]*N;Eph=[sum(p)for p in ps]
 for j,p in enumerate(ps):
  for t in p:W[j]*=pf[t]
 norm=diag=0
 for ix,e in enumerate(es):
  d=sum((e>>i&1)*(e>>(L+i)&1)for i in range(L))
  ns=sum(((e>>i&1)+(e>>(L+i)&1))**2 for i in range(L))
  for j,p in enumerate(ps):
   v=q[ix*N+j]**2*W[j];norm+=v;diag+=v*(5*d-16*ns+25*Eph[j])
 assert norm>0
 D={(p,q,s):Dint(p,q,s)for p in range(K+1)for q in range(K+1)for s in (-1,1)}
 assert all(v==alternate_D(*k) for k,v in D.items())
 hop=0;nn=0
 for b in range(L-1):
  u,v=b,b+1
  trans=[]
  for j,p in enumerate(ps):
   budget=K-Eph[j]+p[u]+p[v]
   spectator=W[j]//(pf[p[u]]*pf[p[v]])
   for x in range(budget+1):
    for y in range(budget-x+1):
     qq=list(p);qq[u]=x;qq[v]=y;dest=pid[tuple(qq)]
     scale=2*K-x-p[u]-y-p[v];assert scale>=0
     f=alternate_D(x,p[u],-1)*alternate_D(y,p[v],1)*spectator*pp[scale]
     if f:trans.append((j,dest,f))
  for ix,e in enumerate(es):
   for s in range(2):
    i=s*L+v;j=s*L+u
    if (e>>j&1) and not(e>>i&1):
     f,sign=hop_sign(e,i,j);assert sign==1
     fi=ei[f];p0=ix*N;q0=fi*N
     hop+=sum(q[p0+p]*q[q0+qq]*z for p,qq,z in trans)*sign
     nn+=len(trans)
 lo,hi=expbounds(F(16,25))
 Edi=F(diag,5*norm)
 h=F(-2*hop,pp[-1]*norm)
 upper=Edi+h*(lo if h<0 else hi)
 lower=Edi+h*(hi if h<0 else lo)
 return dict(L=L,K=K,dimension=len(q),norm=norm,diag5=diag,hop_scaled=hop,hop_den=pp[-1],hop_terms=nn,lower_total=str(lower),upper_total=str(upper),upper_per_site=str(up(upper/L)))
def MAIN(data):
 result=[run(x)for x in data]
 u={x['L']:F(x['upper_per_site']) for x in result}
 # Use exact unrounded block energy upper for final.
 v={x['L']:F(x['upper_total'])for x in result}
 print(json.dumps(dict(blocks=result,AP32_O32=str(up((5*v[6]+v[2])/32)),AP504=str(up(v[6]/6))),separators=(',',':')),flush=True)
if __name__=='__main__':
 data=json.loads(''.join(iter(lambda:sys.stdin.readline().strip(),'END'))) if len(sys.argv)>1 and sys.argv[1]=='STDIN' else json.loads(Path('witness.json').read_text())
 MAIN(data)
