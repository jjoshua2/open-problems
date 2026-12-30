from fractions import Fraction as F
from math import lcm,isfinite
from pathlib import Path
from struct import pack
import hashlib,json
A=Path('../ap16_coherent_joint_author')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
read=lambda n:json.loads((A/n).read_text())
base=json.loads(Path('base-factors.json').read_text());assert base==read('base-factors.json')
U0=list(map(F,base['unary0']));UA=list(map(F,base['unary_alpha']));P=list(map(F,base['p_upper']))
D=[list(map(F,r)) for r in base['delta']];R=[list(map(F,r)) for r in base['g']]
q=dict(tuple(map(int,l.split())) for l in (A/'q.tsv').read_text().splitlines());assert len(q)==257
QHASH=sha(A/'q.tsv');assert QHASH==sha(Path('../ap16_coherent_boundarysafe_author/q.tsv'))
canon={};edges={};cnt={}
for l in Path('census.tsv').read_text().splitlines():
 s,r,n,es=l.split('\t');s,r=int(s),int(r);canon[s]=r;cnt[r]=cnt.get(r,0)+1;edges[s]=dict(tuple(map(int,e.split(':'))) for e in es.split(','))
reps=sorted(q);idx={s:i for i,s in enumerate(reps)}
authorgraph=[list(map(int,l.split())) for l in (A/'graph.tsv').read_text().splitlines()]
assert authorgraph==[[s,cnt[s]]+[idx[canon[edges[s][i]]] if i in edges[s] else -1 for i in range(16)] for s in reps]
def affine(s,labels):
 k=[a+8 for a in labels];assert len(k)==16 and all(0<=x<=16 for x in k)
 b0=sum(U0[x] for x in k);ba=sum(UA[x] for x in k)+F(1,8);bd=bg=F(0)
 for i,a in enumerate(k):
  b=k[(i+1)%16];t=edges[s].get(i);bd+=(1 if t is None else -1)*D[a][b];bg+=R[a][b]
  if t is not None:b0+=F(q[canon[t]],q[s])*P[a+b]
 return b0,ba,bd,bg
def evalrow(a,b):return a[0]+sum(x*y for x,y in zip(a[1:],b))
cuts={}
for l in Path('../ap16_coherent_boundarysafe_peer/rows.tsv').read_text().splitlines():
 s,m,w,num,rat,labs=l.split('\t');s=int(s);path=tuple(map(int,labs.split(',')))
 a=affine(s,path);assert evalrow(a,(F(1,8),F(1,32),F(1,32)))==F(rat)+F(1,64)
 cuts[s,path]=a
 for k in (-8,0,8):cuts[s,(k,)*16]=affine(s,(k,)*16)
def text(c):return ''.join('\t'.join(map(str,(s,*path,*c[s,path])))+'\n' for s,path in sorted(c))
assert text(cuts)==(A/'initial-cuts.tsv').read_text()
pr=read('protocol.json')
assert pr['method']=='highs-ds' and pr['rounds']==24 and pr['initial_cut_count']==len(cuts)==1028
assert pr['q_sha']==QHASH and pr['bounds']==[[0,.25],[0,.125],[0,.125],[None,None]]
assert pr['options']==dict(presolve=True,maxiter=10000,primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9,threads=1)
assert all(x=='1' for x in pr['threads'].values()) and len(pr['threads'])==3
def quant(t):
 f=F(t)*2**32;g=abs(f);n,r=divmod(g.numerator,g.denominator)
 return F((n+(2*r>=g.denominator))*(-1 if f<0 else 1),2**32)
el=0;rows_total=0
for i in range(1,25):
 pre=f'round{i:02d}'
 master=A/(pre+'-master.tsv');assert text(cuts)==master.read_text()
 s=read(pre+'-solve.json');assert s['round']==i and s['master_sha']==sha(master) and s['cuts']==len(cuts) and s['status']==0 and s['success'] and 0<=s['nit']<=10000
 native=s['native'];assert len(native)==4 and all(isfinite(x) for x in native)
 vals=[cuts[k] for k in sorted(cuts)];arr=b''.join(pack('<4d',float(v[1]),float(v[2]),float(v[3]),-1.) for v in vals)+b''.join(pack('<d',-float(v[0])) for v in vals)
 assert hashlib.sha256(arr).hexdigest()==s['float_matrix_sha']
 a=tuple(quant(v) for v in native[:3]);assert all(0<=v<=b for v,b in zip(a,[F(1,4),F(1,8),F(1,8)]))
 pp=read(pre+'-parameters.json');assert pp==dict(round=i,alpha=str(a[0]),delta=str(a[1]),g=str(a[2]),q_sha=QHASH,denominator=2**32,numerators=[int(v*2**32) for v in a])
 if i==24:assert pp==read('candidate.json') and (A/'candidate.json').read_bytes()==(A/(pre+'-parameters.json')).read_bytes()
 u=[x+a[0]*y for x,y in zip(U0,UA)];di=[[a[1]*v for v in r] for r in D];ri=[[a[2]*v for v in r] for r in R];ae=a[0]/8
 M=lcm(*(v.denominator for v in u+P+[x for r in di+ri for x in r]+[ae]))
 expected=dict(M=str(M),unary=[str(int(v*M)) for v in u],edge=[str(int(v*M)) for v in P],delta=[[str(int(v*M)) for v in r] for r in di],g=[[str(int(v*M)) for v in r] for r in ri],alpha_interp=str(int(ae*M)))
 assert expected==read(pre+'-factors.json')
 z=read(pre+'-separation.json');assert z['round']==i and z['rows_sha']==sha(A/(pre+'-rows.tsv')) and z['factors_sha']==sha(A/(pre+'-factors.json')) and z['elapsed']>=el;el=z['elapsed']
 new={};allrat=[]
 # This is exact evaluation of recorded witnesses, NOT rerun of first23 maximizations.
 for line in (A/(pre+'-rows.tsv')).read_text().splitlines():
  p=line.split();s,num,ratio=int(p[0]),int(p[1]),F(p[2]);path=tuple(map(int,p[3:19]));vals=tuple(map(F,p[19:]))
  assert vals==affine(s,path) and ratio==evalrow(vals,a)==F(num,M*q[s]);assert (s,path) not in new
  new[s,path]=vals;allrat.append((ratio,s,path));rows_total+=1
 assert [s for s,path in new]==reps
 worst=min(allrat,key=lambda z:(-z[0],z[1],z[2]))
 assert F(z['rho'])==worst[0] and z['global_s']==worst[1] and z['global_k']==list(worst[2])
 novel=sum(k not in cuts for k in new);assert novel==z['novel']
 if i<24:cuts.update(new)
 assert len(cuts)==z['cut_count_after']
 print('round',i,'protocol exact receipt checks PASS; cuts',len(cuts),'novel',novel)
assert rows_total==24*257
print('All24 solver status/native/dyadic/master hashes and all6168 recorded witness evaluations match; no LP or first23 DP rerun')
