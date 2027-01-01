from itertools import combinations, product
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,os,resource,time,sys
from collections import defaultdict
DEADLINE=float(os.environ['HARD_DEADLINE'])
START=float(os.environ['HARD_START'])
I=((1,0),(0,1),(-1,0),(0,-1))
def req(c,msg):
 if not c:raise ValueError(msg)
def now():return time.time()
def guard():
 req(now()<DEADLINE-5,'wall cap')
 req(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<512*1024,'RSS cap')
 size=sum(p.stat().st_size for p in Path('.').iterdir() if p.is_file())+sum(q.stat().st_size for p in Path('.').iterdir() if p.is_dir() and p.name!='INDEX' for q in p.rglob('*') if q.is_file())
 req(size<128*2**20,'scratch cap')
 return size
def write(path,d):
 st=json.dumps(d,indent=2,sort_keys=True,default=str)+'\n'
 req(guard()+len(st)<128*2**20,'scratch serialization cap')
 Path(path).write_text(st)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def gi(z):
 req(type(z)is tuple and len(z)==2 and all(type(t)is int for t in z),'Gaussian integer type')
 return z
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def sub(a,b):return (a[0]-b[0],a[1]-b[1])
def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def sc(a,n):
 req(type(n)is int,'integer scale')
 return a[0]*n,a[1]*n
def conj(a):return a[0],-a[1]
def phase(k):req(type(k)is int,'integer phase');return I[k%4]
def div(a,p):
 req(type(p)is int and p>0 and a[0]%p==0 and a[1]%p==0,'Bareiss exact divide')
 return a[0]//p,a[1]//p
def herm(A):
 n=len(A);req(n>0 and all(len(r)==n for r in A),'matrix square')
 for i in range(n):
  for j in range(n):
   gi(A[i][j]);req(A[i][j]==conj(A[j][i]),'Hermitian')
def bareiss(A):
 herm(A);M=[r.copy() for r in A];prev=1;piv=[];steps=0
 for k in range(len(M)):
  p,im=M[k][k];req(im==0,'imaginary pivot')
  if p<=0:return {'pass':False,'pivots':piv+[p],'nonpositive_at':k,'divisions':steps}
  piv.append(p)
  for i in range(k+1,len(M)):
   for j in range(k+1,len(M)):
    M[i][j]=div(sub(sc(M[i][j],p),mul(M[i][k],M[k][j])),prev);steps+=1
   for j in range(k+1,i+1):
    req(M[i][j]==conj(M[j][i]) if j==i else True,'real diagonal')
  for i in range(k+1,len(M)):
   for j in range(k+1,len(M)):
    req(M[i][j]==conj(M[j][i]),'trailing Hermitian')
  prev=p
 return {'pass':True,'pivots':piv,'divisions':steps}
def occupied(m,L):
 return [i for i in range(L) if (m>>i)&1]
def sign_perm(p):
 return -1 if sum(x>y for j,x in enumerate(p) for y in p[j+1:])%2 else 1
def trans(m,perm):
 src=occupied(m,len(perm));dest=[perm[i] for i in src]
 return sum(1<<i for i in dest),sign_perm(dest)
def car(m,i,j):
 req(type(i)is int and type(j)is int and i!=j,'CAR indices')
 req(m>>j&1 and not(m>>i&1),'legal hop')
 p=(m&((1<<j)-1)).bit_count()
 r=m^(1<<j)
 p+=(r&((1<<i)-1)).bit_count()
 dest=r^(1<<i);s=-1 if p%2 else 1
 lo,hi=sorted((i,j));between=m&((1<<hi)-(1<<(lo+1)))
 req(s==(-1 if between.bit_count()%2 else 1),'CAR alternate interval sign')
 return dest,s
def edges_validate(edges,L):
 req(len(edges)==len(set(edges)) and all(type(i)is int and type(j)is int and 0<=i<j<L for i,j in edges),'edge duplicate/shape')
def graph_h(L,N,edges,V,weights=None):
 edges_validate(edges,L)
 masks=[sum(1<<i for i in inds) for inds in combinations(range(L),N)];masks.sort()
 H={};hops=0;diag_events=0;hoplog=[];diags=[]
 for m in masks:
  d=sum(bool(m>>i&1) and bool(m>>j&1) for i,j in edges)
  row={m:V*d} if V*d else {};diag_events+=d;diags.append([m,d,V*d])
  for i,j in edges:
   for dest,src in ((i,j),(j,i)):
    if m>>src&1 and not(m>>dest&1):
     z,s=car(m,dest,src);v=-s*(1 if weights is None else weights.get((i,j),1));req(z not in row,'duplicate destination')
     row[z]=v;hops+=1;hoplog.append([m,z,dest,src,s,v])
  H[m]=row
 for m,row in H.items():
  for z,v in row.items():req(H[z].get(m,0)==v,'full H symmetric')
 return masks,H,diag_events,hops,hoplog,diags
def covariance(masks,H,perms):
 tc={m:[trans(m,p) for p in perms] for m in masks}
 cnt=0
 for m,row in H.items():
  for g,(mg,sm) in enumerate(tc[m]):
   req(H[mg].get(mg,0)==row.get(m,0),'diagonal covariance')
   for z,v in row.items():
    if z==m:continue
    zg,sz=tc[z][g]
    req(H[mg].get(zg,0)==sm*sz*v,'hop covariance');cnt+=1
 return tc,cnt
def ring_perms():return [tuple((a+g)%4 for a in range(4)) for g in range(4)]
def ring_control():
 e=sorted({tuple(sorted((a,(a+1)%4))) for a in range(4)})
 masks,H,*_=graph_h(4,1,e,0)
 tc,cnt=covariance(masks,H,ring_perms())
 energies=[]
 for k in range(4):
  m=1;mapping={z:(g,s) for g,(z,s) in enumerate(tc[m])};x=(0,0)
  for z,v in H[m].items():
   g,s=mapping[z];x=add(x,sc(phase(k*g),v*s))
  req(x[1]==0,'ring eigen real');energies.append(x[0])
 req(energies==[-2,0,2,0],'ring eig control')
 # Actual signed N2 stabilizer: {0,2} under translation 2 swaps occupied wedge.
 q=(1<<0)|(1<<2);z,s=trans(q,ring_perms()[2]);req((z,s)==(q,-1),'N2 signed stabilizer')
 accepted=[k for k in range(4) if phase(2*k)==(-1,0)];req(accepted==[1,3],'N2 character control')
 # AP seam breaks literal unphased covariance, and duplicate edge rejected.
 _,Hbad,*_=graph_h(4,1,e,0,weights={(0,3):-1})
 try:covariance(masks,Hbad,ring_perms())
 except ValueError:pass
 else:raise ValueError('AP wrong seam accepted')
 return energies,accepted
def control():
 req(os.sched_getaffinity(0)=={7},'CPU affinity')
 req(resource.getrlimit(resource.RLIMIT_AS)[0]<=512*2**20,'AS cap')
 source=json.load(open('inputs/sources/source.json'))
 req(source['model']=='tV' and source['lattice']=='square' and source['n_sites']==16 and source['boundary']=='P' and source['params']=={'Nf':5,'V':10} and source['instance_id']=='tV/square_16_P_5_10','source mismatch')
 req(sha('inputs/DESIGN.md')=='0be30e4ace488f3e29a1e1d1d71637c4a1b3fe64eff7862797cb26da4a244e8a','design mismatch')
 req(sha('inputs/post-audit.json')=='cc1633c60323f128e0a275882a978915636d5adc7ac86ee35dd7d7b1098484a9','audit mismatch')
 energies,accepted=ring_control()
 A=[[(3,0),(1,1)],[(1,-1),(2,0)]]
 a=bareiss(A);req(a['pass'] and a['pivots']==[3,4],'positive Gaussian proof')
 B=[[(1,0),(0,2)],[(0,-2),(1,0)]]
 b=bareiss(B);req(not b['pass'] and b['pivots']==[1,-3],'indefinite complex control')
 c=bareiss([[(0,0),(0,0)],[(0,0),(1,0)]]);req(not c['pass'] and c['pivots']==[0],'zero pivot')
 # Rational 2x2 LDL check independently of Gaussian Bareiss.
 D0=F(3);l=(F(1,3),F(-1,3));D1=F(2)-D0*(l[0]**2+l[1]**2)
 req(D0*D1==4 and D1==F(4,3),'generic rational LDL')
 def checknum(x):gi(x)
 def gram(g):
  req(type(g)is int and g==16,'Gram norm')
 def completeness(chars):
  req(len(chars)==len(set(chars))==16,'momentum completeness')
 def ph_identity(N,shift):
  req(shift==40*(8-N),'PH shift')
 def badcar():
  z,s=car(0b0101,3,0);req(-s==car(z,0,3)[1],'inverted CAR sign')
 rejects=[lambda:bareiss([[(1,1)]]),lambda:checknum((True,0)),lambda:checknum((1.0,0)),lambda:phase(True),lambda:phase(1.5),lambda:div((1,0),2),lambda:gram(15),lambda:gram(True),lambda:edges_validate([(0,1),(0,1)],4),lambda:badcar(),lambda:ph_identity(3,199),lambda:completeness(list(product(range(4),repeat=2))[:-1])]
 for f in rejects:
  try:f()
  except (ValueError,TypeError):pass
  else:raise ValueError('malformed control accepted')
 req(phase(0)==(1,0) and phase(1)==(0,1) and phase(2)==(-1,0) and phase(3)==(0,-1),'phases')
 write('CONTROLS.json',{'status':'PASS','generic_ring_energies':energies,'N2_accepted_characters':accepted,'positive':a,'indefinite':b,'zero_pivot':c,'rational_LDL_d':[str(D0),str(D1)],'negative_controls':len(rejects)+1,'scope':'generic only; source metadata checked; no target basis or matrix constructed'})
def target():
 req(json.load(open('CONTROLS.json'))['status']=='PASS','controls required')
 req(Path('PRELOCK.sha256').exists(),'prelock required')
 guard()
 # literal target construction starts here only
 L=16; N=3; V=10
 E=sorted({tuple(sorted((4*x+y,4*((x+1)%4)+y))) for x,y in product(range(4),repeat=2)}|{tuple(sorted((4*x+y,4*x+(y+1)%4))) for x,y in product(range(4),repeat=2)})
 req(len(E)==32,'target edge count')
 seams=[(i,j) for i,j in E if abs(i//4-j//4)==3 or abs(i%4-j%4)==3];req(len(seams)==8,'seams')
 masks,H,ev,hopcnt,hoplog,diags=graph_h(L,N,E,V)
 req(len(masks)==560 and ev==448 and hopcnt==5824,'target counts')
 gs=list(product(range(4),repeat=2))
 perms=[tuple(4*((a//4+dx)%4)+(a%4+dy)%4 for a in range(16)) for dx,dy in gs]
 tc,cov=covariance(masks,H,perms);req(cov==93184,'covariance count')
 gidx={g:i for i,g in enumerate(gs)}
 comp=0
 for m in masks:
  for g,(z,s) in zip(gs,tc[m]):
   for h,(zz,ss) in zip(gs,tc[z]):
    gh=((g[0]+h[0])%4,(g[1]+h[1])%4)
    req(tc[m][gidx[gh]]==(zz,s*ss),'translation group comp');comp+=1
 req(comp==143360,'group count')
 for m in masks:
  req(len({z for z,s in tc[m]})==16,'free orbit')
 reps=[];omap={}
 for m in masks:
  if m in omap:continue
  r=len(reps);reps.append(m);req(m==min(z for z,s in tc[m]),'canonical rep')
  for g,(z,s) in zip(gs,tc[m]):
   req(z not in omap,'orbit overlap');omap[z]=(r,g,s)
 req(len(reps)==35 and len(omap)==560,'orbit complete')
 write('PHYSICAL.json',{'masks':masks,'edges':E,'seams':seams,'hops':hoplog,'diagonals':diags,'translations':[{ 'mask':m,'mapped':tc[m]} for m in masks],'perms':perms,'translation_group':gs,'representatives':reps,'orbit_map':[[m,*omap[m]] for m in masks],'counts':{'masks':560,'legal_CAR_hops':hopcnt,'occupied_bond_events':ev,'covariance':cov,'group_composition':comp,'translations':len(masks)*len(gs)}})
 print('full physical counts PASS',len(masks),hopcnt,cov,comp,flush=True)
 # 16 exact complete character blocks of size35
 chars=list(product(range(4),repeat=2));req(len(chars)==16,'characters')
 blocks=[];factors=[];allpass=True
 # Orthogonality of all character pairs by literal finite phase sum.
 for a in chars:
  for b in chars:
   v=(0,0)
   for g in gs:v=add(v,phase((a[0]-b[0])*g[0]+(a[1]-b[1])*g[1]))
   req(v==((16,0) if a==b else (0,0)),'character orthogonality')
 for kx,ky in chars:
  guard()
  B=[[(0,0) for _ in reps] for _ in reps]
  for s,m in enumerate(reps):
   for z,v in H[m].items():
    r,(dx,dy),sgn=omap[z]
    B[r][s]=add(B[r][s],sc(phase(kx*dx+ky*dy),sgn*v))
  herm(B)
  A=[[add(sc(v,25),(181,0) if i==j else (0,0)) for j,v in enumerate(row)] for i,row in enumerate(B)]
  herm(A)
  f=bareiss(A)
  blocks.append({'momentum':[kx,ky],'B':B,'shifted_A':A})
  factors.append({'momentum':[kx,ky],**f})
  write('MATRICES.json',blocks);write('MINORS.json',factors)
  print('momentum',kx,ky,'PD',f['pass'],'minor count',len(f['pivots']),flush=True)
  if not f['pass']:
   allpass=False;break
 if allpass:
  req(len(blocks)==len(factors)==16 and sum(len(b['B']) for b in blocks)==560 and sum(len(f['pivots']) for f in factors)==560,'complete PD checks')
  # Exact inherited implication arithmetic already frozen; re-evaluate only after gate.
  e4=(F('-6.024374478504'),F('-6.024374478503'));e8=(F('-1.057894059911091'),F('-1.057894059911090'))
  mu=((e8[0]-e4[1])/4,(e8[1]-e4[0])/4);mir=(40-mu[1],40-mu[0])
  Ls={0:F(0),1:F(-4),2:F(-6),3:F(-181,25)}
  margins={n:l-e4[1]+(4-n)*F('1.23') for n,l in Ls.items()}
  cm={n:l-e4[1]+(4-n)*mu[0] for n,l in Ls.items()}
  req(min(margins.values())>0 and F('1.23')<mu[0]<=mu[1]<F('1.25'),'physical implication')
  write('RESULT.json',{'status':'AUTHOR PASS','lower_N3':F(-181,25),'pd_strict':True,'character_blocks':16,'dimension_total':560,'pivots':560,'crossing_mu':mu,'right_crossing_mu':mir,'margin_at_crossing':cm,'margin_neighborhood':margins,'left_N4_interval_min_width':mu[0]-F('1.23'),'half_plateau_min_width':mir[0]-mu[1],'resources':{'wall_from_start':now()-START,'rss_KiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'scratch_bytes':guard(),'affinity':list(os.sched_getaffinity(0))}})
 else:
  write('RESULT.json',{'status':'CERTIFICATE NONWIN','pd_strict':False,'completed_blocks':len(blocks),'no_physics_promotion':True,'reason':'nonpositive leading principal minor','resources':{'wall_from_start':now()-START,'rss_KiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'scratch_bytes':guard(),'affinity':list(os.sched_getaffinity(0))}})
if __name__=='__main__':
 req(len(sys.argv)==2,'mode')
 if sys.argv[1]=='control':control()
 elif sys.argv[1]=='target':target()
 else:raise ValueError('bad mode')
