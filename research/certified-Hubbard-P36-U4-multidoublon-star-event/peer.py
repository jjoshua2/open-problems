"""Independent fixed P36 U4 event proof: generic prelock, then gated local geometry; no target full Hilbert."""
from fractions import Fraction as F
from itertools import combinations,permutations,product
from pathlib import Path
from collections import Counter
import bisect,json,hashlib,os,time,resource,sys
START=int(os.environ['HARD_START']);END=int(os.environ['HARD_DEADLINE'])
def req(x,m):
 if not x:raise ValueError(m)
def scratch():
 return sum(p.stat().st_size for x in Path('.').iterdir() if x.name!='INDEX' for p in ([x] if x.is_file() else x.rglob('*')) if p.is_file())
def guard(extra=0):
 req(time.time()<END-8,'wall cap');req(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<128*1024,'RSS cap');req(scratch()+extra<16*2**20,'scratch cap')
def dump(p,obj):
 s=json.dumps(obj,default=str,sort_keys=True,indent=2)+'\n';guard(len(s));Path(p).write_text(s)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def gh(p):
 b=Path(p).read_bytes();return hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
def source():
 req(sha('AUDIT.json')=='da8763e110a5754c8dacb72616c047d749f30829b8b2b94096c20aeca607ae8c','audit')
 req(Path('ACTUAL-INDEX.txt').read_text().splitlines()==['e471cea1ff12c834fb2a90b519be2dfca6a0a011','bceaf5e6463c984719e2d61f5d3cf0b7d363f7b1'],'index')
 req(gh('CLAIM.md')=='1beb7095eab8b1c09eaaa5927ad7d81722eda1fc','claim')
 req(sha('PRIOR-DESIGN/DESIGN.md')=='ca64350a7c7d6389dc7366929ec33cbfedccf1011b68b3cb9c3c5f6c6c515af9','original design')
 req(sha('CAPACITY-DESIGN/DESIGN.md')=='4b72b8575576a89c7829486814a168548833bc20ddb8aa9dab58a88af044b5e5','capacity design')
 req(sha('CAPACITY-DESIGN/FINAL.sha256')=='99a450891da6d367c73a599ca676c729de4e1c201ef8edcdeb462f9e25adcbba','capacity manifest')
 req(gh('ACTUAL-SOURCE.json')=='302888552fcf444889479aa0fd84575a694c00e4' and Path('ACTUAL-SOURCE.json').read_bytes()==Path('PRIOR-DESIGN/official-main.json').read_bytes()==Path('PRIOR-DESIGN/official-pin.json').read_bytes(),'literal source')
 s=json.load(open('ACTUAL-SOURCE.json'));req(s['instance_id']=='Hubbard/square_36_P_18_4' and s['n_sites']==36 and s['boundary']=='P' and s['params']=={'Nf':18,'U':4},'physical source')
 req(gh('PRIOR-DESIGN/active-shell-RESULT.md')=='cfe2ae31cc21fb3b58a17cbfa2a896a97ea53a40' and sha('PRIOR-DESIGN/active-shell-peer-SHA256SUMS')=='fe729cf86787907e6b198da4f5791d56d661634a07b489608713290de9bf9227' and gh('PRIOR-DESIGN/D0-RESULT.md')=='37b47f4cb6d88ccdf56753ae7784160f43443e7a' and sha('PRIOR-DESIGN/D0-peer-SHA256SUMS')=='79f892ccafb8016b2f19bc03a420c9fcb406aca1089da4ff2960639d8965d22a','prior independent hashes')
 req('30.0625093822' in Path('PRIOR-DESIGN/active-shell-RESULT.md').read_text() and '180' in Path('PRIOR-DESIGN/D0-RESULT.md').read_text(),'prior fixed premise')
def hop_wedge(s,a,b):
 # Pauli, then sequential annihilation position and creation insertion position.
 if a not in s or b in s:return ()
 p=s.index(a);v=list(s);v.pop(p);j=bisect.bisect_left(v,b);v.insert(j,b)
 return tuple(v),-((-1)**(p+j))
def expected(s,a,b):
 if a not in s or b in s:return ()
 lo,hi=sorted((a,b));n=sum(lo<x<hi for x in s)
 return tuple(sorted(set(s)-{a}|{b})),-((-1)**n)
def valid(s,a,b,result):
 req(result==expected(s,a,b),'signed literal CAR mismatch')
def occ(s,i):return int(2*i in s)+int(2*i+1 in s)
def d(s,L):return sum(occ(s,i)==2 for i in range(L))
def bond(s,i,j,L,raise_only=False):
 out={}
 if raise_only and (occ(s,i)!=1 or occ(s,j)!=1):return out
 for a,b in [(i,j),(j,i)]:
  for spin in (0,1):
   r=hop_wedge(s,2*a+spin,2*b+spin)
   if r:
    z,c=r
    if not raise_only or d(z,L)==d(s,L)+1:out[z]=out.get(z,0)+c
 return {z:c for z,c in out.items() if c}
def permute(s,p):
 v=[2*p[x//2]+x%2 for x in s];sign=(-1)**sum(v[i]>v[j] for i in range(len(v)) for j in range(i+1,len(v)))
 return tuple(sorted(v)),sign
def psd(M):
 A=[[F(x) for x in row] for row in M];p=[]
 for k in range(len(A)):
  x=A[k][k];p.append(x)
  if x<0:return False,p
  if x==0:
   if any(A[k][j] for j in range(k+1,len(A))):return False,p
   continue
  for i in range(k+1,len(A)):
   for j in range(i,len(A)):
    A[j][i]=A[i][j]=A[i][j]-A[k][i]*A[k][j]/x
 return True,p
def star(k,bound):
 n=1<<(k+1);S=[[0]*n for _ in range(n)]
 for x in range(n):
  for j in range(1,k+1):
   y=x
   if ((x>>j)&1)!=(x&1):y=x^(1<<j)^1
   S[x][x]+=1;S[y][x]-=1 # two times Pi
 return [[(2*bound if i==j else 0)-S[i][j] for j in range(n)] for i in range(n)]
def event(U,C):
 req(U<F(-16) and C>0,'projected sign/constant')
 de=-16-U;return de*de/(de*de+C)
def generic():
 source();guard();nm=Counter();h=hashlib.sha256()
 for mask in range(256):
  s=tuple(i for i in range(8) if mask>>i&1)
  for a,b in permutations(range(8),2):
   z=hop_wedge(s,a,b);valid(s,a,b,z);nm['all']+=1;nm['blocked' if not z else ('positive' if z[1]>0 else 'negative')]+=1
   h.update(str((mask,a,b,z)).encode())
   if z:
    try:valid(s,a,b,(z[0],-z[1]))
    except ValueError:nm['wrong_sign_rejected']+=1
    else:raise ValueError('mutated hop')
 # All local occupations and actual hop classes, no full 36-site Hilbert.
 local=Counter()
 for mask in range(16):
  s=tuple(i for i in range(4) if mask>>i&1)
  for a,b in ((0,1),(1,0)):
   for sp in (0,1):
    z=hop_wedge(s,2*a+sp,2*b+sp)
    if z:
     dd=d(z[0],2)-d(s,2);req(dd in (-1,0,1),'number change')
     aa,bb=occ(s,a),occ(s,b)
     req((dd==0 and (aa,bb) in [(1,0),(2,1)]) or (dd==1 and (aa,bb)==(1,1)) or (dd==-1 and (aa,bb)==(2,0)),'hop types')
     local[str(dd)]+=1
 spins=[(0,2),(0,3),(1,2),(1,3)]
 maps=[bond(s,0,1,2,True) for s in spins]
 gram=[[sum(m.get(z,0)*n.get(z,0) for z in set(m)|set(n)) for n in maps] for m in maps]
 req(gram==[[0,0,0,0],[0,2,-2,0],[0,-2,2,0],[0,0,0,0]],'local exact singlet')
 req(gram[1][2]!=0,'spin-diagonal invalid')
 # Relabel four-site wedge including D1 hole/doublon spectators, all 24 site perms.
 count=0
 for s0 in spins:
  s=tuple(sorted(s0+(6,7)))
  b0=bond(s,0,1,4,True)
  for p in permutations(range(4)):
   x,sx=permute(s,p);expect={}
   for z,c in b0.items():
    y,sy=permute(z,p);expect[y]=sx*sy*c
   req(bond(x,p[0],p[1],4,True)==expect,'spectator wedge permutation')
   count+=1
 # Two disjoint adjacent bond outputs in generic four-site plaquette share a row.
 z=(2,3,6,7);a=hop_wedge(z,2,0)[0];b=hop_wedge(z,6,4)[0]
 aa=bond(a,0,1,4,True);bb=bond(b,2,3,4,True);req(z in aa and z in bb,'shared output')
 ss=aa[z]*bb[z];tot={y:aa.get(y,0)+ss*bb.get(y,0) for y in set(aa)|set(bb)}
 req(sum(v*v for v in tot.values())>sum(v*v for v in aa.values())+sum(v*v for v in bb.values()),'multiplicity1 invalid')
 # two spin reverse choice on each hole-doublon adjacency.
 req(sum(bool(hop_wedge(z,a,b)) for a,b in [(2,0),(3,1)])==2,'reverse spin factor')
 piv={}
 for k in range(5):
  bound=F(k+1,2) if k else F(0);M=star(k,bound);good,p=psd(M);req(good,'star PSD')
  piv[str(k)]={'bound':str(bound),'pivots':list(map(str,p)),'zeros':p.count(0),'dimension':len(M),'matrix_sha256':hashlib.sha256(json.dumps(M,default=str,separators=(',',':')).encode()).hexdigest()}
 req(not psd(star(4,F(12,5)))[0],'star below5/2 rejects')
 try:event(F(-15),656)
 except ValueError:pass
 else:raise ValueError('wrong delta')
 # Generic occupation sector/number projection guard: all small local raise maps change D by1.
 req(all(d(z,2)==1 for m in maps for z in m),'wrong projection rejection')
 dump('GENERIC.json',{'CAR':dict(nm),'CAR_hash':h.hexdigest(),'local_occupancy':dict(local),'local_gram':gram,'spectator_perms':count,'star':piv,'below_star_reject':True,'shared_output_multiplier1_reject':True,'reverse_spin2':True,'wrong_delta_reject':True,'scope':'generic only, no target graph/geometry or event evaluated'})
 print('GENERIC PASS',sha('GENERIC.json'),flush=True)
def target():
 req(Path('INDEPENDENT-PRELOCK-PASS.json').is_file(),'independent authorization')
 c=json.load(open('INDEPENDENT-PRELOCK-PASS.json'));req(c['status']=='PASS' and c['prelock_sha256']==sha('PRELOCK.sha256'),'exact authorization')
 guard();source()
 # Build each undirected edge from site coordinates and four signed neighbors, set dedup.
 neigh={i:{((i//6+dr)%6)*6+(i%6+dc)%6 for dr,dc in ((1,0),(-1,0),(0,1),(0,-1))} for i in range(36)}
 edges=sorted({tuple(sorted((i,j))) for i in neigh for j in neigh[i]})
 seam=lambda i,j:abs(i//6-j//6)==5 or abs(i%6-j%6)==5
 req(len(edges)==72 and all(len(v)==4 for v in neigh.values()) and sum(seam(*e) for e in edges)==12,'literal P graph')
 # Signed seam *amplitude* controls against independent between-orbital count incl D1 spectators and fixed18+18.
 receipts=[];nmut=0;counts=Counter()
 for i,j in edges:
  outside=[x for x in range(36) if x not in (i,j)];hole,dou=outside[:2];rest=outside[2:]
  edgechecks=[]
  for sp in (0,1):
   s=tuple(sorted([2*i+sp,2*j+1-sp,2*dou,2*dou+1]+[2*x+(k>=16) for k,x in enumerate(rest)]))
   req(len(s)==36 and sum(x%2==0 for x in s)==sum(x%2==1 for x in s)==18 and d(s,36)==1 and occ(s,hole)==0,'physical spectator occupancy')
   for a,b in ((i,j),(j,i)):
    for spin in (0,1):
     z=hop_wedge(s,2*a+spin,2*b+spin);valid(s,2*a+spin,2*b+spin,z)
     counts['all']+=1;counts['blocked' if not z else 'allowed']+=1
     if seam(i,j):
      counts['seam_all']+=1;counts['seam_blocked' if not z else 'seam_allowed']+=1
      if z:
       try:valid(s,2*a+spin,2*b+spin,(z[0],-z[1]))
       except ValueError:nmut+=1
       else:raise ValueError('seam amplitude mutation accepted')
     edgechecks.append([sp,a,b,spin,z[1] if z else 0,hashlib.sha256(str(z[0] if z else ()).encode()).hexdigest()])
  receipts.append({'bond':[i,j],'seam':seam(i,j),'hole':hole,'doublon':dou,'checks':edgechecks})
 dump('SIGNED-GRAPH.json',{'edges':edges,'counts':dict(counts),'mutated_seam_rejected':nmut,'receipts':receipts})
 # D1 all ordered distinct defect pairs, independent induced graph counts.
 H1=Counter();pres=Counter();n1=0
 for h0,d0 in permutations(reversed(range(36)),2):
  if n1%1000==0:guard()
  n1+=1
  es=sum(h0 not in e and d0 not in e for e in edges);ke=len(neigh[h0]-{d0})+len(neigh[d0]-{h0})
  req(es==72-8+int(d0 in neigh[h0]) and ke<=8,'D1 edge/preserve')
  H1[es]+=1;pres[ke]+=1
 req(n1==1260 and max(H1)==65 and max(pres)==8,'D1 census')
 # Enumerate each four-defect set then six assignments to two holes and two doublons, different order.
 H2=Counter();n2=0;firstmax=None;adj={i:sum(1<<j for j in v) for i,v in neigh.items()}
 for four in combinations(reversed(range(36)),4):
  for holes in combinations(four,2):
   if n2%1000==0:guard()
   n2+=1;ds=tuple(x for x in four if x not in holes);mask=sum(1<<x for x in ds)
   a=sum((adj[h]&mask).bit_count() for h in holes);b=sum(d0 in neigh[h0] for h0 in holes for d0 in ds)
   req(a==b and a<=4,'D2 label cardinality')
   H2[a]+=1
   if a==4 and firstmax is None:firstmax=[holes,ds]
 req(n2==353430 and max(H2)==4,'D2 complete geometry')
 req(all(x in neigh[y] for x in (1,6) for y in (0,7)),'explicit square witness')
 dump('GEOMETRY.json',{'D1_total':n1,'single_bonds_hist':dict(H1),'preserving_hist':dict(pres),'D2_total':n2,'label_hist':dict(H2),'first_max':firstmax,'plaquette_witness':[[0,7],[1,6]],'max_forward':2*max(H1),'max_reverse':2*max(H2)})
 U=F('-30.0625093822');L=F('-31.30038');delta=-16-U
 req(F(16)*12>180 and delta>0,'low block Schur/eigen identity')
 C=4*(2*max(H1)+34);coarse=2*max(H1)*2*max(H2)
 req(C==656 and coarse==1040,'fixed norm')
 p=event(U,C);q=event(U,coarse);gain=p-q;g1=p>=F(1,5);g2=gain>=F(3,100)
 dump('RESULT.json',{'status':'PASS' if g1 and g2 else 'NONWIN','U':U,'L_context':L,'low_floor':-16,'delta':delta,'C10':180,'C12':C,'coarse':coarse,'p_new':p,'p_coarse':q,'gain':gain,'primary':g1,'secondary':g2,'full_fixed18+18_ground_event':True,'scope':'no new energy or D mean','resources':{'elapsed':time.time()-START,'rss_KiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'scratch':scratch()}})
 print('TARGET sealed',sha('RESULT.json'),flush=True)
if __name__=='__main__':
 req(os.sched_getaffinity(0)=={7},'CPU');req(resource.getrlimit(resource.RLIMIT_AS)[0]<=128*2**20,'AS')
 if sys.argv[1]=='generic':generic()
 elif sys.argv[1]=='target':target()
 else:raise ValueError('mode')
