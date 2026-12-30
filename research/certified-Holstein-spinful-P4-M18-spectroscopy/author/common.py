from pathlib import Path
from fractions import Fraction as F
import hashlib,json,math
def sha(n):return hashlib.sha256(Path(n).read_bytes()).hexdigest()
def blob(n):
 b=Path(n).read_bytes();return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
assert blob('source.json')=='df64642fe15619252f1adb2942a7502f4156b4dc'
assert blob('prior-spectroscopy.md')=='e4b2a65d63cae29296efdc942d8992be5db724a2'
assert blob('prior-M10.md')=='6e4dfcac9139e9bda57d45bb8ae8cdc537aca251'
src=json.loads(Path('source.json').read_text());assert src['instance_id']=='Holstein/chain_4_P_e4_w4_g2' and src['n_sites']==4 and src['boundary']=='P' and src['params']==dict(t=1,w=4,g=2,spinless=False,N_up=2,N_dn=2)
M=18;J=19
sectors=[('ground',2,2,0,57,F(-10150,1000)),('singlet',2,2,2,51,F(-10150,1000)),('triplet',3,1,0,27,F(-8500,1000))]
FACT=[math.factorial(i) for i in range(J+1)]
ENER=(-2,0,2,0)
def dump(n,data):Path(n).write_text(json.dumps(data,indent=2)+'\n')
def tsv(n,rows):Path(n).write_text(''.join('\t'.join(map(str,r))+'\n' for r in rows))
def basis(M,nu,nd,K):
 A=[a for a in range(16) if a.bit_count()==nu];B=[b for b in range(16) if b.bit_count()==nd]
 E=[]
 for a in A:
  for b in B:
   em=a|(b<<4);occ=tuple(k for k in range(8) if em>>k&1)
   mom=sum(k%4 for k in occ)%4;ke=sum(ENER[k%4] for k in occ)
   E.append((em,occ,mom,ke))
 states=[];diags=[]
 for r in range(M+1):
  for x in range(r+1):
   for y in range(r-x+1):
    z=r-x-y
    for em,occ,mom,ke in E:
     if (mom+x+2*y+3*z)%4==K:
      states.append((em,x,y,z));diags.append(4*r+ke-4)
 index={s:i for i,s in enumerate(states)};assert len(index)==len(states)
 edges=[];pos=neg=0
 for i,(em,x,y,z) in enumerate(states):
  if x+y+z==M:continue
  occ=[k for k in range(8) if em>>k&1]
  for src in occ:
   rem=em^(1<<src);sign0=(-1)**((em&((1<<src)-1)).bit_count())
   for p in (1,2,3):
    dst=(src//4)*4+(src%4-p)%4
    if rem>>dst&1:continue
    sign1=(-1)**((rem&((1<<dst)-1)).bit_count());sign=-sign0*sign1
    em2=rem|(1<<dst);ph=[x,y,z];ph[p-1]+=1
    j=index[(em2,*ph)];assert j>i
    edges.append((i,j,sign,ph[p-1],src,dst,p));pos+=sign>0;neg+=sign<0
 assert len({(i,j) for i,j,*_ in edges})==len(edges)
 W=[FACT[M]//(FACT[x]*FACT[y]*FACT[z]) for em,x,y,z in states]
 assert all(W[i]==W[j]*n for i,j,sg,n,*_ in edges)
 assert all(FACT[M]%(FACT[x]*FACT[y]*FACT[z])==0 for em,x,y,z in states)
 assert len(W)==len(diags)==len(states)
 return states,index,diags,edges,W,dict(M=M,nu=nu,nd=nd,K=K,n=len(states),creation=len(edges),positive=pos,negative=neg)
