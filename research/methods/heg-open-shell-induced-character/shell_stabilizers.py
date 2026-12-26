from itertools import product,permutations
from collections import Counter
from functools import lru_cache
# signed permutations represented by tuple of signed one-based source coordinate
def action(g,v):return tuple(v[abs(i)-1]*(1 if i>0 else -1)for i in g)
def mul(a,b):return tuple(b[abs(i)-1]*(1 if i>0 else -1)for i in a)
def groups(typ):
 p=permutations((1,2,3))if typ=='bcc'else [(1,2,3),(2,1,3)]
 G=tuple(tuple(a*b for a,b in zip(x,y))for x in p for y in product((-1,1),repeat=3));idx={g:i for i,g in enumerate(G)}
 E=idx[(1,2,3)];T=tuple(tuple(idx[mul(a,b)]for b in G)for a in G)
 def closure(H,g):
  S=set(H)|{g};front=list(S)
  while front:
   i=front.pop()
   for j in tuple(S):
    for k in (T[i][j],T[j][i]):
     if k not in S:S.add(k);front.append(k)
  return frozenset(S)
 Hs={frozenset([E])};Q=list(Hs)
 while Q:
  H=Q.pop()
  for g in range(len(G)):
   if g not in H:
    K=closure(H,g)
    if K not in Hs:Hs.add(K);Q.append(K)
 # all closures step-generator enumeration yields every subgroup; verify composition and inverse in finite group
 assert all(T[i][j]in H for H in Hs for i in H for j in H)
 return G,Hs
def orbits(S,G,H):
 left=set(S);out=[]
 while left:
  r=min(left);o={action(G[i],r)for i in H}
  assert o<=left
  left-=o;out.append(tuple(sorted(o)))
 return out
def choose(O,n):
 d={0:()}
 for o in O:
  for k,v in tuple(d.items()):
   if k+len(o)<=n and k+len(o)not in d:d[k+len(o)]=v+o
 return d.get(n)
for typ,nums in [('bcc',[27,32,64,108,216,256,512]),('rect',[18])]:
 G,Hs=groups(typ)
 print(typ,'group',len(G),'subgroups',len(Hs),flush=True)
 # physical reciprocal shell: BCC p even total, rect (2mx,2my,3mz).
 p=sorted((sum(x*x for x in a),a)for a in product(range(-8,9),repeat=3)if ((sum(a)%2==0)if typ=='bcc' else (a[0]%2==a[1]%2==a[2]%3==0)))
 for n in nums:
  m=p[n-1][0];assert m<81
  S={a for k,a in p if k==m};L={a for k,a in p if k<m};f=n-len(L)
  O=orbits(S,G,range(len(G)));assert choose(O,f)is None
  maximal=0;chosen=None;hh=None
  for H in sorted(Hs,key=lambda x:(-len(x),tuple(sorted(x)))):
   if len(H)<maximal:break
   w=choose(orbits(S,G,H),f)
   if w is not None:
    maximal=len(H);chosen=w;hh=H;break
  occ=L|set(chosen);assert len(occ)==n
  stab={i for i,g in enumerate(G)if {action(g,v)for v in occ}==occ}
  assert stab==set(hh) # maximal proven by exhaustive subgroup enumeration + subset sum
  # wedge character, check homomorphism using direct transformed order and inversion parity.
  O0=sorted(occ);ii={v:i for i,v in enumerate(O0)}
  def eps(g):
   a=[ii[action(g,v)]for v in O0];return (-1)**sum(a[i]>a[j]for i in range(n)for j in range(i+1,n))
  chi={i:eps(G[i])for i in stab}
  mulidx={g:i for i,g in enumerate(G)}
  assert all(chi[mulidx[mul(G[i],G[j])]]==chi[i]*chi[j]for i in stab for j in stab)
  lex=set(a for k,a in p[:n]);l_stab=[i for i,g in enumerate(G)if {action(g,v)for v in lex}==lex]
  print(typ,n,'shell',m,'lower',len(L),'shell_size',len(S),'fill',f,'full_orbit_sizes',[len(o)for o in O],'max_spatial_stab',maximal,'lex_stab',len(l_stab),'chosen_momentum',tuple(sum(a[i]for a in occ)for i in range(3)),'character',Counter(chi.values()),flush=True)
