from pathlib import Path
from fractions import Fraction as F
import hashlib,json,math
def sha(n):return hashlib.sha256(Path(n).read_bytes()).hexdigest()
def blob(n):
 b=Path(n).read_bytes();return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
assert blob('source.json')=='66acfa604f05e249be83d4c342102dda6b96bf38'
assert blob('prior-first-audit.md')=='e1a76c08389c24bdb8515b38a1a975effffa54a0'
assert blob('prior-ground-audit.md')=='374647249be63b955ef2c458e2264c690dc71041'
src=json.loads(Path('source.json').read_text(),parse_float=F);assert src['instance_id']=='Holstein/chain_6_P_f1_w1_g1.41421' and src['n_sites']==6 and src['boundary']=='P' and src['params']==dict(t=1,w=1,g=F(141421356237,10**11),spinless=True,N=1)
G=141421356237;D=10**11;C=G*G;B=6*D*D;c=F(C,B)
M=18;J=19;FACT=[math.factorial(i) for i in range(J+1)];card=(-2,-1,1,2,1,-1)
def dump(n,data):Path(n).write_text(json.dumps(data,indent=2)+'\n')
def tsv(n,rows):Path(n).write_text(''.join('\t'.join(map(str,r))+'\n' for r in rows))
def basis(m):
 states=[]
 for r in range(m+1):
  for a in range(r+1):
   for b in range(r-a+1):
    for c0 in range(r-a-b+1):
     for d in range(r-a-b-c0+1):
      e=r-a-b-c0-d;states.append((a,b,c0,d,e))
 assert len(states)==math.comb(m+5,5)
 ix={s:i for i,s in enumerate(states)};assert len(ix)==len(states)
 edges=[]
 for i,s in enumerate(states):
  if sum(s)==m:continue
  for k in range(5):
   t=list(s);t[k]+=1;j=ix[tuple(t)];assert j>i
   edges.append((i,j,k+1,t[k]))
 assert len(edges)==5*math.comb(m+4,5) and len({(i,j) for i,j,*_ in edges})==len(edges)
 return states,ix,edges
def diag(s,m):return B*(sum(s)+card[(m+sum((j+1)*x for j,x in enumerate(s)))%6])-C
def metric(s,R):
 n=sum(s);f=math.prod(FACT[x] for x in s);assert FACT[R]%f==0
 return C**n*B**(R-n)*(FACT[R]//f)
