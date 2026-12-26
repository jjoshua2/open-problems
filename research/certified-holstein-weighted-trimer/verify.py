import itertools,math,json,gzip,base64,struct,sys
from fractions import Fraction as F
S=600;MU=-600;M=10;R=2
def need(x,msg):
 if not x:raise ValueError(msg)
def verify(W,u,d,q):
 L=len(W);N=u+d;states=[(a,b)for a in range(1<<L)for b in range(1<<L)if a.bit_count()==u and b.bit_count()==d];D=len(states);ix={x:i for i,x in enumerate(states)};ph=list(itertools.product(range(M+1),repeat=L));P=len(ph);px={x:i for i,x in enumerate(ph)}
 need(len(q)==D*P and all(type(v)==int and v>0 for v in q),'positive witness')
 # nearest-site CAR in species-major basis: annihilate then create; interspecies spectators cancel.
 def car(x,i,create):
  if bool(x&(1<<i))==create:return None
  return x^(1<<i),(-1)**((x&((1<<i)-1)).bit_count())
 hops=[];occ=[]
 for a,b in states:
  x=a|(b<<L);H=[]
  occ.append([((a>>i)&1)+((b>>i)&1)for i in range(L)])
  for off in (0,L):
   for j in range(L-1):
    for i,k in [(off+j,off+j+1),(off+j+1,off+j)]:
     y=car(x,k,False)
     if y is None:continue
     z=car(y[0],i,True)
     if z is None:continue
     need(y[1]*z[1]==1,'local CAR sign')
     H.append(ix[(z[0]&((1<<L)-1),z[0]>>L)])
  need(len(H)==len(set(H)),'no duplicate hopping')
  hops.append(H)
 minimum=None;count=0
 for e in range(D):
  for m in itertools.product(range(M+2),repeat=L):
   z=tuple(min(k,M)for k in m);i=e*P+px[z];v=q[i]
   # scale S times R (integer all denominators)
   row=R*(sum(w*k for w,k in zip(W,m))-MU*N)*v
   row-=R*(S//2)*sum(q[h*P+px[z]]for h in hops[e])
   for j,k in enumerate(m):
    g=W[j]*occ[e][j]
    need(W[j]*R>=g,'nonnegative infinite-tail slope')
    if k>=M:row-=R*g*R*v
    else:
     zp=list(z);zp[j]+=1;row-=R*g*q[e*P+px[tuple(zp)]]
    if k>M:row-=g*k*v
    elif k:
     zp=list(z);zp[j]-=1;row-=R*g*k*q[e*P+px[tuple(zp)]]
   need(row>=0,('negative row',W,u,d,e,m,row))
   if minimum is None or row*minimum[1]<minimum[0]*v:minimum=(row,v)
   count+=1
 need(count==D*(M+2)**L,'row census')
 return dict(W=W,u=u,d=d,dim=D*P,checked=count,margin=str(F(minimum[0],R*minimum[1])))
def read(p):
 z=gzip.decompress(base64.b64decode(open(p).read()))
 need(len(z)%8==0,'packed uint64')
 return list(struct.unpack('<'+'Q'*(len(z)//8),z))
def geometry(L,P):
 # explicit actual open clipped or periodic consecutive triple coverage.
 site=[0]*L;num=[0]*L;edge={}
 for k in (range(L) if P else range(-2,L)):
  cells=[(j,(k+j)%L if P else k+j)for j in range(3)if P or 0<=k+j<L]
  need(len(set(x for _,x in cells))==len(cells),'injectivity')
  ws=[228,144,228]
  for j,x in cells:site[x]+=ws[j];num[x]+=1
  for (j,x),(k,y) in zip(cells,cells[1:]):
   need(k==j+1,'clipped contiguous')
   t=tuple(sorted((x,y)));edge[t]=edge.get(t,0)+1
 expected={tuple(sorted((i,(i+1)%L)))for i in range(L if P else L-1)}
 need(set(edge)==expected and set(edge.values())=={2}and set(site)=={S}and set(num)=={3},'exact cover')
 return dict(L=L,P=P,sites=L,bonds=len(edge),local_patches=L if P else L+2,floor=str(F(3*4*MU,S)))
if __name__=='__main__':
 need(len(sys.argv)==12,'ten witness paths plus source manifest')
 paths=iter(sys.argv[1:11]);rows=[]
 for W in [[228,144],[228,144,228]]:
  for u,d in [(0,1),(0,2),(1,1),(1,2),(2,2)]:rows.append(verify(W,u,d,read(next(paths))))
 # all other sectors: n0 nonnegative; spin exchange and reversal; singleton square shift -228/600 n² >= -n for n<=2.
 need(all(-F(228,S)*n*n>=F(MU,S)*n for n in range(3)),'singleton square')
 source=json.load(open(sys.argv[11]));out=[];need(len(source)==7,'actual source count')
 for s in source:
  d=s['metadata'];need(s['sha']==s['live']and s['equal'] and d['model']=='Holstein'and d['lattice']=='chain'and d['boundary'] in ('O','P')and d['params']=={'t':1,'w':1,'g':1,'spinless':False,'N_up':2,'N_dn':2},'actual source')
  r=geometry(d['n_sites'],d['boundary']=='P');r['id']=d['instance_id'];out.append(r)
 print(json.dumps({'blocks':rows,'geometries':out},indent=2))
