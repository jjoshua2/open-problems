"""Exact integer MPS norm/H via FLINT; arbitrary local nonorthogonal metric."""
import json,sys,time,gzip,base64,hashlib
from exact_transfer import charge_sparse
t0=time.perf_counter()
from pathlib import Path
from fractions import Fraction as Q
from math import ceil
import numpy as np
from flint import fmpz_mat
from local_exactF import geometry,d,ix,D,v,mz,pows,digits,E,op,H,dot,maxabs,ups,downs,zs,shift
assert d==3
F=lambda X:fmpz_mat(X.shape[0],X.shape[1],[int(x)for x in X.flat])
assert hashlib.sha256(Path('checkerboard_S1_2x6.json').read_bytes()).hexdigest()=='fff148901d16eea969408a4f25b75a5727ac3f7d19bffea1049204b63043aa73'
assert hashlib.sha256(Path('selected_integer.json').read_bytes()).hexdigest()=='a62435b6a4034010952ad820231cec4ca59435e7f16a457015e9e1a7185c4c05'
w=json.loads(Path('selected_integer.json').read_text());nx,ny=w['nx'],w['ny'];coords=list(map(tuple,w['coords']));N=nx*ny
assert len(coords)==N and set(coords)=={(x,y)for x in range(nx)for y in range(ny)}
# derive geometry from independent full ring graph, not just source screen links.
links={(2,0):[(6+i+j,i+k)for i in (0,2,4)for j in (0,1)for k in (0,1)],(0,1):[(i,j)for i in (5,11)for j in (0,6)]}
es0=[]
for x in range(nx):
 for y in range(ny):
  a=x*ny+y
  for dx,dy in [(2,0),(0,1)]:
   X,Y=x+dx//2,y+dy
   if X<nx and Y<ny:es0.extend((a,X*ny+Y,i,j)for i,j in links[dx,dy])
es,_=geometry({'nx':nx,'ny':ny,'seams':es0})
keys=list(map(tuple,w['keys']))
# Exact reflection x->19-x, block snake reversal; local x swap last six trit labels.
assert [(nx-1-x,y) for x,y in coords]==coords[::-1]
Vset={(x,y)for x in range(2*nx)for y in range(6*ny)}
from itertools import product,combinations
full=set()
for x,y in product(range(-1,2*nx),range(-1,6*ny)):
 if (x+y)%2!=1:continue
 for a,b in combinations([(x,y),(x+1,y),(x,y+1),(x+1,y+1)],2):
  if a in Vset and b in Vset:full.add(frozenset((a,b)))
turn=lambda a:(2*nx-1-a[0],a[1]);assert len(full)==656 and {frozenset(map(turn,e))for e in full}==full
rot=(ix%(3**6))*3**6+ix//(3**6);assert np.array_equal(rot[rot],ix) and np.array_equal(mz[rot],mz)
assert {tuple(sorted(((a+6)%12,(b+6)%12)))for a,b in E}=={tuple(sorted((a,b)))for a,b in E}
# Build raw source columns once, rotate literal ket trit positions.
assert keys[0]==(-1,'I',0)
cache={(-1,'I',0):v}
for k,t,p in keys:
 if (k,t,p) in cache:continue
 if p==0:
  if t.startswith('D'):
   j=int(t[1:]);assert 0<=k<12 and 0<=j<12 and j!=k and maxabs(v)*3<2**62
   cache[k,t,p]=op(op(v,k,'Z'),j,'Z')+op(op(v,k,'P'),j,'M')+op(op(v,k,'M'),j,'P')
  else:cache[k,t,p]=op(v,k,t)
 else:
  a=cache[k,t,p-1];assert maxabs(a)*138<2**62;cache[k,t,p]=H(a)+18*a
Araw=np.stack([cache[k]for k in keys],1);del cache
AR=Araw[rot,:]
groups={m:np.array([i for i,k in enumerate(keys)if shift[k[1]]==m])for m in [-1,0,1]}
rows={m:np.flatnonzero(mz==m)for m in [-1,0,1]}
pp=[keys.index((k,{'P':'M','M':'P','Z':'Z','I':'I'}.get(t,t),p))for k,t,p in keys]
for j,(k,t,p)in enumerate(keys):
 assert np.all(Araw[mz!=shift[t],j]==0) and np.all(AR[mz!=shift[t],j]==0)
 assert np.array_equal(Araw[:,j],(-1 if t=='Z' else 1)*Araw[::-1,pp[j]])
 assert np.array_equal(AR[:,j],(-1 if t=='Z' else 1)*AR[::-1,pp[j]])
dloc=len(keys);G=np.zeros((dloc,dloc),dtype=object);H0=G.copy()
for m,g in groups.items():
 r=rows[m];A=Araw[np.ix_(r,g)];G[np.ix_(g,g)]=dot(A,AR[np.ix_(r,g)])
 VV=np.stack([H(AR[:,j])[r]for j in g],1);H0[np.ix_(g,g)]=dot(A,VV)
del A,VV
P={}
for k in range(12):
 for t in 'ZPM':
  delta=shift[t];out=np.zeros((dloc,dloc),dtype=object)
  for m,g in groups.items():
   if m+delta not in groups:continue
   f=groups[m+delta]
   if t=='Z':
    a=rows[m];out[np.ix_(f,g)]=dot(Araw[np.ix_(a,g)],zs[k][a,None]*AR[np.ix_(a,g)])
   else:
    a=(ups[k] if t=='P' else downs[k]);a=a[mz[a]==m];b=a+delta*pows[k]
    out[np.ix_(f,g)]=dot(Araw[np.ix_(b,f)],AR[np.ix_(a,g)])
  P[k,t]=out
 print('local mixed',k,flush=True)
assert np.array_equal(G,G.T) and np.array_equal(H0,H0.T)
for k in range(12):
 assert np.array_equal(P[k,'Z'].T,P[(k+6)%12,'Z']) and np.array_equal(P[k,'P'].T,P[(k+6)%12,'M'])
del Araw,AR
H=H0
print('EXACT local mixed ready',time.perf_counter()-t0,flush=True)
dloc=len(keys);tloc=time.perf_counter()
# Check full MPS fixed total magnetic number at exact integer level, including zero boundaries.
qs=w['q'];assert qs[0]==[0] and qs[-1]==[0] and len(qs)==N+1
sh={'I':0,'Z':0,'P':1,'M':-1,**{'D'+str(j):0 for j in range(12)}};sig=[-1 if t=='Z'else 1 for k,t,r in keys]
A=[];B=[]
for k,tw in enumerate(w['tensors']):
 shape=tuple(tw['shape']);assert shape==(len(qs[k]),dloc,len(qs[k+1]))
 assert tw['encoding']=='gzip-i4-le'
 raw=gzip.decompress(base64.b64decode(tw['data'],validate=True))
 assert hashlib.sha256(raw).hexdigest()==tw['sha256'] and len(raw)==4*np.prod(shape)
 T=np.frombuffer(raw,dtype='<i4').reshape(shape).astype(object)
 assert all(type(x)is int for x in T.flat)
 for l,j,r in zip(*np.nonzero(T)):assert qs[k][l]+sh[keys[j][1]]==qs[k+1][r]
 A.append(T);B.append(T[:,pp,:]*np.array(sig,dtype=object)[None,:,None])
# Pair geometry MPO with grouped face-pair operators (sum of constituent edges).
idx={xy:i for i,xy in enumerate(coords)};terms=[]
groups={(2,0):[((6+i,7+i),(i,i+1))for i in (0,2,4)],(0,1):[((5,11),(0,6))]}
flat=[]
for x,y in coords:
 for dx,dy in groups:
  X,Y=x+dx//2,y+dy
  if X>=nx or Y>=ny:continue
  a,b=idx[x,y],idx[X,Y]
  for I,J in groups[dx,dy]:
   flat.extend((x*ny+y,X*ny+Y,i,j)for i in I for j in J)
   for t,u in [('Z','Z'),('P','M'),('M','P')]:
    V=sum(P[i,t]for i in I);W=sum(P[j,u]for j in J)
    terms.append((a,b,F(V),F(W))if a<b else (b,a,F(W),F(V)))
assert sorted(flat)==sorted(es)
G=F(G);H=F(H)
cuts=[(['s']if k==0 else ['e']if k==N else ['s','e']+[j for j,(a,b,V,W)in enumerate(terms)if a<k<=b])for k in range(N+1)]
mpo=[]
for k in range(N):
 a={x:i for i,x in enumerate(cuts[k])};b={x:i for i,x in enumerate(cuts[k+1])};W=[]
 if 's'in a and 's'in b:W.append((a['s'],b['s'],G))
 if 'e'in a and 'e'in b:W.append((a['e'],b['e'],G))
 W.append((a['s'],b['e'],H))
 for j,(i,l,V,U)in enumerate(terms):
  if k==i:W.append((a['s'],b[j],V))
  elif k==l:W.append((a[j],b['e'],U))
  elif i<k<l:W.append((a[j],b[j],G))
 mpo.append((len(a),len(b),W))
ph=[sh[t]for k,t,p in keys]
AR=[x.transpose(2,1,0)for x in reversed(A)];FR=[x.transpose(2,1,0)for x in reversed(B)]
qr=[[-m for m in q]for q in reversed(qs)];qfr=list(reversed(qs))
nr,hr=charge_sparse(A,AR,qs,qr,ph,mpo,G,lambda k,n:print('REFLECT',k,n,flush=True));t1=time.perf_counter()
nfr,hfr=charge_sparse(A,FR,qs,qfr,ph,mpo,G,lambda k,n:print('REFLECTFLIP',k,n,flush=True));t2=time.perf_counter()
assert hashlib.sha256(Path('result.json').read_bytes()).hexdigest()=='f3df48bac73953241788c13be2f548ba9e56386dbe305604fa90aa75ecbe0d86'
prior=json.load(open('result.json'));assert prior['N']==240 and prior['internal']==656 and prior['crossing']==64
n0,h0,nf,hf=[int(prior[k])for k in ('norm_self','H_self','norm_cross','H_cross')]
norm=n0+nf+nr+nfr;num=h0+hf+hr+hfr;assert norm>0
e=Q(num,12*N*norm);u=Q(ceil(e*10**9),10**9);assert u<Q(prior['upper'])
odn=n0+nf-nr-nfr;odh=h0+hf-hr-hfr;assert odn>0
out=dict(norm_R=str(nr),H_R=str(hr),norm_RF=str(nfr),H_RF=str(hfr),norm_sum=str(norm),num_sum=str(num),upper=str(u),raw4=str(4*u),rayleigh=str(e),old=prior['upper'],odd_E=str(Q(odh,12*N*odn)),odd_norm=str(odn),N=12*N,internal=20*N+len(es),crossing=36*N-20*N-len(es),local_s=tloc-t0,reflect_s=t1-tloc,flip_s=t2-t1,cold_s=t2-t0)
print('FINAL',json.dumps(out),flush=True)
