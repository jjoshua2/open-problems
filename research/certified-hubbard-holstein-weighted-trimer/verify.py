import json,gzip,base64,struct,itertools,math,sys
from fractions import Fraction as F
P=[
 ['u04g05','0.4','0.5','0.5','0.5','0.75','-0.425','-0.26',2],
 ['u04g061','0.4','0.5','0.612373','0.8','0.85','-0.635','-0.365',3],
 ['u08g059','0.8','0.5','0.591609','0.6','0.77','-0.503','-0.305',3],
 ['u0025g035','0.025','0.5','0.353554','0.31','0.73','-0.275','-0.18',2],
 ['u1w5','1','5','2.236068','0.84','0.68','-0.84','-0.56',1]]

def need(x,m):
 if not x:raise ValueError(m)
def data(param,L,u,d,M):
 _,U,w,g,a,mid,l3,l2,R=param;U,w,g,a,mid,l3,l2=map(F,(U,w,g,a,mid,l3,l2));mu=U/2-2*g*g/w;W=[(1-mid)/2,mid,(1-mid)/2][:L];ell=l3 if L==3 else l2
 coeff=[*[x*w for x in W],*[x*g for x in W],*[x*U for x in W],*[x*mu for x in W],a/2,ell];S=math.lcm(*(x.denominator for x in coeff))*R
 ints=[int(x*S)for x in coeff];need(all(F(x,S)==y for x,y in zip(ints,coeff)),'exact coefficients')
 ww,gg,uu,mm=[ints[i*L:(i+1)*L]for i in range(4)];hop,l=ints[-2:]
 need(all(wi*R>=2*gi for wi,gi in zip(ww,gg)),'tail slope')
 st=[(x,y)for x in range(1<<L)for y in range(1<<L)if x.bit_count()==u and y.bit_count()==d];idx={x:i for i,x in enumerate(st)};ph=list(itertools.product(range(M+1),repeat=L));px={x:i for i,x in enumerate(ph)}
 occ=[];hops=[];ed=[]
 def car(x,i,create):
  if bool(x&(1<<i))==create:return None
  return x^(1<<i),(-1)**((x&((1<<i)-1)).bit_count())
 for x,y in st:
  ns=[((x>>j)&1)+((y>>j)&1)for j in range(L)];ds=[((x>>j)&1)*((y>>j)&1)for j in range(L)];occ.append(ns);ed.append(sum(uu[j]*ds[j]-mm[j]*ns[j]for j in range(L)))
  H=[];xy=x|(y<<L)
  for off in (0,L):
   for j in range(L-1):
    for i,k in [(off+j,off+j+1),(off+j+1,off+j)]:
     z=car(xy,k,False)
     if z is None:continue
     v=car(z[0],i,True)
     if v is None:continue
     need(z[1]*v[1]==1,'local CAR');H.append(idx[(v[0]&((1<<L)-1),v[0]>>L)])
  need(len(H)==len(set(H)),'hop uniqueness');hops.append(H)
 return S,ww,gg,hop,l,ed,st,occ,hops,ph,px,R
def check(param,L,u,d,M,q):
 S,ww,gg,hop,l,ed,st,occ,hops,ph,px,R=data(param,L,u,d,M);D=len(st);N=len(ph)
 need(len(q)==D*N and all(type(v)==int and v>0 for v in q),'positive weights')
 count=0;minimum=None
 for e in range(D):
  for m in itertools.product(range(M+2),repeat=L):
   z=tuple(min(k,M)for k in m);v=q[e*N+px[z]];row=R*(sum(w*k for w,k in zip(ww,m))+ed[e]-l)*v-R*hop*sum(q[h*N+px[z]]for h in hops[e])
   for j,k in enumerate(m):
    g=gg[j]*occ[e][j]
    if k>=M:row-=R*g*R*v
    else:
     z2=list(z);z2[j]+=1;row-=R*g*q[e*N+px[tuple(z2)]]
    if k>M:row-=g*k*v
    elif k:
     z2=list(z);z2[j]-=1;row-=R*g*k*q[e*N+px[tuple(z2)]]
   need(row>=0,('negative row',param[0],L,u,d,e,m,row));count+=1
   if minimum is None or row*minimum[1]<minimum[0]*v:minimum=(row,v)
 need(count==D*(M+2)**L,'all rows')
 return dict(group=param[0],L=L,u=u,d=d,M=M,rows=count,dim=D*N,margin=str(F(minimum[0],minimum[1]*S*R)))
def at(q,m=24):
 a=sum((-1)**j*F(q**(2*j+1),2*j+1)for j in range(m))
 b=a+F(q**(2*m+1),2*m+1)
 return a,b
a,b=at(F(1,5));c,d=at(F(1,239));PI=16*a-4*d;need(F(314159,100000)<PI<16*b-4*c<F(314160,100000),'Machin pi')
def coshi(x):
 need(0<=x<=2,'angle');return sum((-1)**k*x**(2*k)/math.factorial(2*k)for k in range(13))
def kinetic(L,B):
 if B=='A':
  need(L%4==0,'AP half');return -8*sum(coshi((2*j+1)*PI/L)for j in range(L//4))
 need(B=='O' and L%2==0,'O half');return -4*sum(coshi(j*PI/(L+1))for j in range(1,L//2+1))
def geom(d,param):
 name,U,w,g,a,mid,l3,l2,R=param;U,w,g,a,mid,l3,l2=map(F,(U,w,g,a,mid,l3,l2));mu=U/2-2*g*g/w;W=[(1-mid)/2,mid,(1-mid)/2];L=d['n_sites'];B=d['boundary'];p=d['params']
 need(d['model']=='HubbardHolstein'and d['lattice']=='chain'and B in ('A','O')and p['spinless']==False and p['N_up']==p['N_dn']==L//2 and F(str(p['t']))==1 and F(str(p['U']))==U and F(str(p['w']))==w and F(str(p['g']))<=g,'actual params')
 # exact local PH symmetry means omitted sectors follow by spin swap and both PH.
 # For (0,0), (0,L) and singleton, operator full square exact; Ueff attractive here.
 need(g*g/w-U/2>=0,'analytic trivial sectors')
 # min for singles =0, filled one species in any patch = sum W*(g²/w-U/2)>=0.
 site=[F(0)]*L;edge={};C={1:0,2:0,3:0}
 for k in (range(L)if B=='A'else range(-2,L)):
  cells=[(j,(k+j)%L if B=='A'else k+j)for j in range(3)if B=='A'or 0<=k+j<L]
  need(len(set(x for j,x in cells))==len(cells),'local injectivity');C[len(cells)]+=1
  for j,x in cells:site[x]+=W[j]
  for (j,x),(k,y) in zip(cells,cells[1:]):
   need(k==j+1,'contiguous');e=tuple(sorted((x,y)));edge[e]=edge.get(e,F(0))+a/2
 expected={tuple(sorted((i,(i+1)%L)))for i in range(L if B=='A'else L-1)}
 need(set(site)=={F(1)}and set(edge)==expected and set(edge.values())=={a},'cover')
 total=C[3]*l3+C[2]*l2+mu*L+(1-a)*kinetic(L,B)
 # outward rational display floor per site, storage total follows exact multiplication.
 lo=F((total*10**9/L).numerator//(total*10**9/L).denominator,10**9)
 need(lo*L<=total,'outward')
 return dict(id=d['instance_id'],per_site=str(lo),total=str(lo*L),patches=C,mu=str(mu),kinetic_lower=str(F((kinetic(L,B)*10**9).numerator//(kinetic(L,B)*10**9).denominator,10**9)))
def read(p):
 z=gzip.decompress(base64.b64decode(open(p).read()));need(len(z)%8==0,'packed q');return list(struct.unpack('<'+'Q'*(len(z)//8),z))
if __name__=='__main__':
 from pathlib import Path
 need(len(sys.argv)==3,'witness manifest + source')
 man=json.load(open(sys.argv[1]));out=[]
 for x in man:
  name,L,u,d,M=x['key'].split('_');p=next(p for p in P if p[0]==name);out.append(check(p,int(L),int(u),int(d),int(M),read(x['key']+'.b64')))
 need(len(out)==18,'all 18 nontrivial sectors')
 need(set((r['group'],r['L'],r['u'],r['d'])for r in out)=={(p[0],L,u,d)for p in P[:3]for L,u,d in [(2,0,1),(2,1,1),(3,0,1),(3,0,2),(3,1,1),(3,1,2)]},'complete PH/spin reps')
 src=json.load(open(sys.argv[2]));rows=[]
 for s in src:
  need(s['sha']==s['live'] and s['equal'],'source hash');d=s['metadata'];p=next(p for p in P[:3]if F(p[1])==F(str(d['params']['U']))and F(p[3])-F(str(d['params']['g']))>=0 and F(p[3])-F(str(d['params']['g']))<F(1,100000));rows.append(geom(d,p))
 need(len(rows)==9,'actual rows');print(json.dumps({'blocks':out,'rows':rows},indent=2))
