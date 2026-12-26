import json,base64,zlib,hashlib,struct,sys
from itertools import combinations,product
from math import comb,factorial
from fractions import Fraction as F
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
def hs(e,i,j):
 assert e>>j&1 and not e>>i&1
 f=e^(1<<j);s=(-1)**((e&((1<<j)-1)).bit_count()+(f&((1<<i)-1)).bit_count())
 return f^(1<<i),s
def Dint(p,q,s):
 return sum(comb(p,r)*comb(q,r)*factorial(r)*4**(p+q-2*r)*5**(2*r)*(-1)**((q-r)if s==1 else (p-r))for r in range(min(p,q)+1))
def altD(p,q,s):
 a=F(s*4,5);v=sum(F(comb(q,k)*factorial(p),factorial(p-q+k))*(-a)**k*a**(p-q+k)for k in range(max(0,q-p),q+1))*5**(p+q)
 assert v.denominator==1
 return int(v)
def interval(d,h,den,norm):
 lo,hi=expbounds(F(16,25));a=F(d,5*norm);b=F(-2*h,den*norm)
 return a+b*(hi if b<0 else lo),a+b*(lo if b<0 else hi)
def block(obj,rev=False):
 L,K=obj['L'],obj['K'];raw=zlib.decompress(base64.b64decode(obj['armor']))
 assert hashlib.sha256(raw).hexdigest()==obj['sha'];q=struct.unpack('<'+'i'*obj['n'],raw)
 es=[sum(1<<i for i in x)+sum(1<<(L+j)for j in y) for x in combinations(range(L),L//2)for y in combinations(range(L),L//2)]
 ps=list(comps(L,K));pid={p:i for i,p in enumerate(ps)}
 N=len(ps);assert len(q)==N*len(es)
 pf=[factorial(i)for i in range(K+1)];pp=[5**i for i in range(2*K+1)]
 W=[1]*N;Eph=[sum(p)for p in ps]
 for j,p in enumerate(ps):
  for t in p:W[j]*=pf[t]
 norm=sum(q[ix*N+j]**2*W[j]for ix in range(len(es))for j in range(N))
 D={(p,q,s):Dint(p,q,s)for p in range(K+1)for q in range(K+1)for s in (-1,1)}
 assert all(v==altD(*k) for k,v in D.items())
 trans=[]
 for b in range(L-1):
  u,v=b,b+1;T=[]
  for j,p in enumerate(ps):
   budget=K-Eph[j]+p[u]+p[v];spectator=W[j]//(pf[p[u]]*pf[p[v]])
   for x in range(budget+1):
    for y in range(budget-x+1):
     qq=list(p);qq[u]=x;qq[v]=y;dest=pid[tuple(qq)]
     scale=2*K-x-p[u]-y-p[v];assert scale>=0
     if rev:f=altD(x,p[u],-1)*altD(y,p[v],1)*spectator*pp[scale]
     else:f=D[x,p[u],1]*D[y,p[v],-1]*spectator*pp[scale]
     if f:T.append((j,dest,f))
  trans.append(T)
 charges=[]
 for site in (0,L-1):
  for spin in (0,1):
   orbital=spin*L+site
   lin=[]
   for j,p in enumerate(ps):
    if Eph[j]>=K:continue
    z=list(p);z[site]+=1;lin.append((j,pid[tuple(z)],W[j]*(p[site]+1)))
   for delta in (-1,1):
    occupied=(delta==-1)
    M={}
    for ix,e in enumerate(es):
     if bool(e>>orbital&1)!=occupied:continue
     en=e^(1<<orbital);sign=(-1)**((e&((1<<orbital)-1)).bit_count())
     assert en not in M
     M[en]=(ix,sign,e)
    z_norm=diag=hop=linear=nn=0
    for e,(ix,sign,old) in M.items():
     dn=sum((e>>i&1)*(e>>(L+i)&1)for i in range(L))
     nnew=[(e>>i&1)+(e>>(L+i)&1)for i in range(L)]
     nold=[(old>>i&1)+(old>>(L+i)&1)for i in range(L)]
     assert nnew[site]-nold[site]==delta and all(nnew[i]==nold[i]for i in range(L)if i!=site)
     ee=5*dn+16*sum(x*x for x in nold)-32*sum(x*y for x,y in zip(nold,nnew))
     base=ix*N
     for j,p in enumerate(ps):
      v=q[base+j]**2*W[j];z_norm+=v;diag+=v*(ee+25*Eph[j])
     linear+=2*20*delta*sum(q[base+p]*q[base+qq]*f for p,qq,f in lin)
     for b,T in enumerate(trans):
      for s in (0,1):
       i,j=s*L+b,s*L+b+1
       if rev:i,j=j,i
       if (e>>j&1) and not(e>>i&1):
        f,sg=hs(e,i,j)
        if f not in M:continue
        fi,sign_f,old_f=M[f];q0=fi*N
        # source phonon changes on each hopped site equal new occupation changes,
        # since fixed shift Δ at charged site on every electronic target.
        hop+=sum(q[base+p]*q[q0+qq]*z for p,qq,z in T)*sg*sign*sign_f;nn+=len(T)
    diag+=linear
    # Normalized to ORIGINAL block ground trial norm, not charged state's norm.
    a,b=interval(diag,hop,pp[-1],norm)
    charges.append(dict(site=site,spin=spin,delta=delta,norm_ch=str(z_norm),weight=str(F(z_norm,norm)),diag5=str(diag),linear5=str(linear),hop_scaled=str(hop),den=str(pp[-1]),terms=nn,energy_lower=str(a),energy_upper=str(b)))
 assert all(F(x['weight'])>=0 for x in charges)
 for site in (0,L-1):
  for spin in (0,1):
   assert sum(F(x['weight'])for x in charges if x['site']==site and x['spin']==spin)==1
 return dict(L=L,K=K,norm=str(norm),charged=charges)
def pair(a,b,old):
 A={(x['site'],x['spin'],x['delta']):x for x in a['charged']};B={(x['site'],x['spin'],x['delta']):x for x in b['charged']}
 k2=F(0);E2lo=E2hi=F(0)
 for spin,delta in product((0,1),(-1,1)):
  x=A[a['L']-1,spin,delta];y=B[0,spin,-delta]
  wx,wy=F(x['weight']),F(y['weight'])
  k2+=wx*wy
  E2lo+=F(x['energy_lower'])*wy+F(y['energy_lower'])*wx
  E2hi+=F(x['energy_upper'])*wy+F(y['energy_upper'])*wx
 assert k2>0
 E0hi=old[a['L']]+old[b['L']]
 best=(E0hi,F(0))
 for j in range(1,2001):
  eps=F(j,10000)
  E=(E0hi-2*eps*k2+eps*eps*E2hi)/(1+eps*eps*k2)
  if E<best[0]:best=E,eps
 U,eps=best;assert U<E0hi and eps>0
 return dict(L1=a['L'],L2=b['L'],K2=str(k2),E2lo=str(E2lo),E2hi=str(E2hi),E0hi=str(E0hi),epsilon=str(eps),upper_total=str(U),upper_per_site=str(up(U/(a['L']+b['L']))),gain_total=str(-up(U-E0hi)))
def main(data,oldobj,rev=False):
 blocks=[block(x,rev)for x in data]
 old={x['L']:F(x['upper_total'])for x in oldobj['blocks']}
 A=next(x for x in blocks if x['L']==6);B=next(x for x in blocks if x['L']==2)
 P=pair(A,A,old);R=pair(A,B,old)
 U32=up((2*F(P['upper_total'])+F(R['upper_total']))/32);U504=up(F(P['upper_total'])/12)
 result=dict(blocks=blocks,pairs=[P,R],AP32_O32=str(U32),AP504=str(U504))
 assert result==json.loads(Path('seam_results.json').read_text())
 print('all exact charged contractions, both paired Rayleigh endpoints PASS')
if __name__=='__main__':
 data=json.loads(''.join(iter(lambda:sys.stdin.readline().strip(),'END'))) if len(sys.argv)>1 and sys.argv[1]=='STDIN' else json.loads(Path('witness.json').read_text())
 main(data['witness'],data['old'],'reverse' in sys.argv[1:])
