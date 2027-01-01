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
 s=json.dumps(obj,default=str,sort_keys=True,indent=2)+'\n';guard(len(s.encode()));req(not Path(p).exists(),'no overwrite');Path(p).write_text(s);guard()
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def gh(p):
 b=Path(p).read_bytes();return hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
def source():
 req(sha('AUDIT.json')=='a558d57dbaf6c8db13e0e9bba20e895b56e2a644f1def74adcc3a58519a3b801','audit')
 req(Path('ACTUAL-INDEX.txt').read_text().splitlines()==['1fb45cdad8ff63ed2c9d9b44347b85d094829e2a','10446da6a0e7190d3f2902783f52b9728f98c5ec'],'index')
 req(gh('CLAIM.md')=='996591efdfbc877c17271d790764f220bcde0360','claim')
 req(sha('DESIGN.md')=='1e013653407970c67f24e0ac01f906d18d08a317a9da4728b0f822aea6fb0009' and gh('DESIGN.md')=='00eb8a6298536f62c5d2511a6be3b6b69c45e111','design')
 req(sha('INDEPENDENT.md')=='d21e5012e7142b24328e2f9e8ddd2f72def10477de6da797a40a1466c1fe5574' and gh('INDEPENDENT.md')=='212cca0de171e1a0d976c4089e33ba330bcfa6ba','independent prospective')
 req(gh('ACTUAL-SOURCE.json')=='302888552fcf444889479aa0fd84575a694c00e4' and Path('ACTUAL-SOURCE.json').read_bytes()==Path('PRIOR-PINS/official-pin.json').read_bytes(),'literal source')
 s=json.load(open('ACTUAL-SOURCE.json'));req(s['instance_id']=='Hubbard/square_36_P_18_4' and s['n_sites']==36 and s['boundary']=='P' and s['params']=={'Nf':18,'U':4},'physical source')
 req(gh('PRIOR-PINS/active-shell-RESULT.md')=='cfe2ae31cc21fb3b58a17cbfa2a896a97ea53a40' and sha('PRIOR-PINS/active-shell-peer-SHA256SUMS')=='fe729cf86787907e6b198da4f5791d56d661634a07b489608713290de9bf9227' and gh('PRIOR-PINS/D0-RESULT.md')=='37b47f4cb6d88ccdf56753ae7784160f43443e7a' and sha('PRIOR-PINS/D0-peer-SHA256SUMS')=='79f892ccafb8016b2f19bc03a420c9fcb406aca1089da4ff2960639d8965d22a','prior independent hashes')
 req(gh('PRIOR-RESULT.md')=='19a75dae879b1d8cf45870e939770737fd570673','prior weighted anchor source')
 req('30.0625093822' in Path('PRIOR-PINS/active-shell-RESULT.md').read_text() and '180' in Path('PRIOR-PINS/D0-RESULT.md').read_text(),'prior fixed premise')
 req('4943854253111575641921/21343854253111575641921' in Path('PRIOR-RESULT.md').read_text(),'prior exact event')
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
def oriented(s,a,b):
 out={}
 if occ(s,a)!=1 or occ(s,b)!=1:return out
 for sp in (0,1):
  z=hop_wedge(s,2*a+sp,2*b+sp)
  if z:out[z[0]]=out.get(z[0],0)+z[1]
 return {k:v for k,v in out.items() if v}

def gram_of(maps):
 return [[sum(x.get(z,0)*y.get(z,0) for z in x.keys()|y.keys()) for y in maps] for x in maps]

def reverse_pairs(neigh,holes,doubs):
 return {(h,d) for h in holes for d in doubs if d in neigh[h]}

def rformula(neigh,h,d,a,b):
 return 1+int(d in neigh[h])+int(b in neigh[h])+int(d in neigh[a])

def weight(neigh,h,d,a,b):
 return 4*(1+int(d in neigh[h]))+2*sum(x in neigh[y] for x in (a,b) for y in (h,d))

def generic_weighted():
 # Independent unrelated four-site cycle with adjacent old defects, plus complete local 16-state orientation tests.
 spins=[(0,2),(0,3),(1,2),(1,3)]
 g0=[[0,0,0,0],[0,1,-1,0],[0,-1,1,0],[0,0,0,0]]
 grams={}
 for a,b in ((0,1),(1,0)):
  maps=[oriented(s,a,b) for s in spins]
  G=gram_of(maps);req(G==g0,'orientation 2Pi');grams[str((a,b))]=G
  for mask in range(16):
   s=tuple(k for k in range(4) if mask>>k&1)
   out=oriented(s,a,b)
   req(all(d(z,2)==d(s,2)+1 for z in out),'oriented raises')
   if occ(s,a)==occ(s,b)==1:
    req(out=={z:q for z,q in bond(s,a,b,2,True).items() if occ(z,a)==0},'orientation exact wedge')
   else:req(not out,'forbidden local occupancy')
 req(gram_of([bond(s,0,1,2,True) for s in spins])==[[2*x for x in row] for row in g0],'both orientations4Pi')
 # For cycle, old defects0,1; singles2,3. r(2->3)=4 and reverse=2.
 g={0:{1,3},1:{0,2},2:{1,3},3:{0,2}}
 for a,b in ((2,3),(3,2)):
  pairs=reverse_pairs(g,{0,a},{1,b})
  req(rformula(g,0,1,a,b)==len(pairs),'generic reverse')
 req(rformula(g,0,1,2,3)==4 and rformula(g,0,1,3,2)==2,'generic cross signs')
 w=weight(g,0,1,2,3);req(w==12 and w==2*(4+2),'weighted orientation sum')
 req(w!=4*(1+1) and w!=w//2,'omitted cross or factor2 rejected')
 # Explicit shared output constructive amplitude: two reverse choices, same output spin row.
 z=(2,3,6,7);a=hop_wedge(z,2,0)[0];b=hop_wedge(z,6,4)[0]
 aa=oriented(a,0,1);bb=oriented(b,2,3)
 req(z in aa and z in bb,'shared oriented output')
 sg=aa[z]*bb[z];norm=sum((aa.get(y,0)+sg*bb.get(y,0))**2 for y in aa.keys()|bb.keys())
 direct=sum(v*v for v in aa.values())+sum(v*v for v in bb.values())
 req(norm>direct and norm<=2*direct,'omit multiplicity rejects, vector Cauchy holds')
 dump('WEIGHTED-GENERIC.json',{'grams':grams,'local16_each':True,'cycle_r':[4,2],'weight':w,'omission_rejected':True,'factor2_rejected':True,'shared_output_norm':norm,'unweighted_direct':direct,'scope':'unrelated generic only'})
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
 generic_weighted()
 print('GENERIC PASS',sha('GENERIC.json'),sha('WEIGHTED-GENERIC.json'),flush=True)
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
 # Forward all D1 layouts, each oriented singlet edge unique. Verify its inverse pair membership and exact r.
 d1=[];f_hist=Counter();inc_hist=Counter();weights_hist=Counter();n1=0;f_count=0
 h_for=hashlib.sha256()
 for h,d0 in permutations(reversed(range(36)),2):
  if n1%1000==0:guard()
  n1+=1;singles=set(range(36))-{h,d0}
  es=[(a,b) for a,b in edges if a in singles and b in singles]
  oldadj=int(d0 in neigh[h]);req(len(es)==64+oldadj,'induced edge count')
  deg={a:len(neigh[a]&singles) for a in singles}
  incidence=sum(deg[x] for x in neigh[h]&singles)+sum(deg[x] for x in neigh[d0]&singles)
  req(incidence==sum(sum(x in neigh[y] for x in (a,b) for y in (h,d0)) for a,b in es),'weighted endpoint incidence')
  req(all(deg[x]<=3 for x in (neigh[h]|neigh[d0])&singles),'neighbor degree cap')
  req(incidence<=(18 if oldadj else 24),'incidence cap')
  local=Counter();seen=set()
  for u,v in es:
   rs=[]
   for a,b in ((u,v),(v,u)):
    hh=frozenset((h,a));dd=frozenset((d0,b));pairs=reverse_pairs(neigh,hh,dd)
    r=rformula(neigh,h,d0,a,b);req(r==len(pairs) and (a,b) in pairs and 1<=r<=4,'forward r and inverse')
    req(hh-{a}=={h} and dd-{b}=={d0},'inverse old layout')
    key=(hh,dd,a,b);req(key not in seen,'duplicate forward');seen.add(key)
    rs.append(r);local[r]+=1;f_hist[r]+=1;f_count+=1
    h_for.update(bytes((h,d0,a,b,r)))
   req(2*sum(rs)==weight(neigh,h,d0,u,v),'oriented weight formula')
  Cblock=F(4*(1+oldadj)*(2*len(es)+34),4)+2*incidence
  req(Cblock<=(364 if oldadj else 212),'analytic proposed C')
  inc_hist[(oldadj,incidence)]+=1;weights_hist[(oldadj,str(Cblock))]+=1
  d1.append([h,d0,oldadj,len(es),incidence,str(Cblock),dict(local)])
 req(n1==1260,'D1 full census')
 # Reverse each D2 unique labelled pattern; exact inverse of every admissible channel, independent enumeration.
 H2=Counter();r_hist=Counter();n2=0;r_count=0;raw=bytearray();h_rev=hashlib.sha256()
 for four in combinations(reversed(range(36)),4):
  for hh in combinations(four,2):
   if n2%1000==0:guard(len(raw))
   n2+=1;dd=tuple(x for x in four if x not in hh)
   pairs=reverse_pairs(neigh,hh,dd);r=len(pairs);req(r<=4,'reverse cap');H2[r]+=1;raw.append(r)
   seen=set()
   for a,b in sorted(pairs):
    h=next(x for x in hh if x!=a);d0=next(x for x in dd if x!=b)
    req(len({h,d0,a,b})==4 and b in neigh[a] and rformula(neigh,h,d0,a,b)==r,'reverse valid forward')
    req(frozenset((h,a))==frozenset(hh) and frozenset((d0,b))==frozenset(dd),'roundtrip reverse')
    key=(h,d0,a,b);req(key not in seen,'duplicate reverse input');seen.add(key)
    r_count+=1;r_hist[r]+=1;h_rev.update(bytes((h,d0,a,b,r)))
 req(n2==353430 and max(H2)==4 and f_count==r_count and r_hist==f_hist,'exact bijection complete')
 req(all(f_hist[r]==r*H2[r] for r in range(1,5)),'reverse multiplicity cardinality')
 guard(len(raw));req(not Path('D2-REVERSE-COUNTS.bin').exists(),'no overwrite');Path('D2-REVERSE-COUNTS.bin').write_bytes(raw);guard()
 dump('GEOMETRY.json',{'D1_total':n1,'D1_rows':d1,'D2_total':n2,'D2_label_hist':dict(H2),'forward_hist':dict(f_hist),'reverse_channel_hist':dict(r_hist),'forward_count':f_count,'reverse_count':r_count,'forward_ordered_sha256':h_for.hexdigest(),'reverse_ordered_sha256':h_rev.hexdigest(),'D2_reverse_counts_sha256':sha('D2-REVERSE-COUNTS.bin'),'incidence_hist':[[*k,v] for k,v in sorted(inc_hist.items())],'Cblock_hist':[[*k,v] for k,v in sorted(weights_hist.items())],'bijection':'explicit inverse map in both directions, local uniqueness and full class census'})
 U=F('-30.0625093822');L=F('-31.30038');delta=-16-U;req(F(16)*12>180 and delta>0,'projected compression')
 C=364;prior=656;coarse=1040
 req(max(F(x[5]) for x in d1)<=C,'fixed universal weighted cap')
 p=event(U,C);q=event(U,prior);c=event(U,coarse)
 req(q==F(4943854253111575641921,21343854253111575641921),'exact previous')
 gain=p-q;g1=p>=F(3,10);g2=gain>=F(1,20)
 dump('RESULT.json',{'status':'PASS' if g1 and g2 else 'NONWIN','U':U,'L_context':L,'low_floor':-16,'delta':delta,'C10':180,'C12':C,'prior_C12':prior,'coarse_C12':coarse,'p_new':p,'p_prior':q,'p_coarse':c,'gain_prior':gain,'gain_coarse':p-c,'primary':g1,'secondary':g2,'all_ground_states':True,'scope':'no new energy, mean, phase, D>=3','resources':{'elapsed':time.time()-START,'rss_KiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'scratch':scratch()}})
 print('TARGET sealed',sha('RESULT.json'),flush=True)
if __name__=='__main__':
 req(os.sched_getaffinity(0)=={7},'CPU');req(resource.getrlimit(resource.RLIMIT_AS)[0]<=128*2**20,'AS')
 if sys.argv[1]=='generic':generic()
 elif sys.argv[1]=='target':target()
 else:raise ValueError('mode')
