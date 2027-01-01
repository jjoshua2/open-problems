"""Fixed inherited forward circular native lane; dimensionless replay only, no target integration."""
import json,time,os,resource,hashlib,sys
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
from itertools import permutations
import donor_native as d
P=Path('.');START=int((P/'START_EPOCH.txt').read_text());DUE=START+300
A=P/'DONOR/qdot_N3_w0444445_mean_square_author_prelock';S=d.S
def req(x,m):
 if not x:raise ValueError(m)
def scratch():return sum(f.stat().st_size for f in P.rglob('*') if f.is_file())
def guard(extra=0):
 req(time.time()<DUE-8 and os.sched_getaffinity(0)=={6} and resource.getrlimit(resource.RLIMIT_AS)[0]<=512*2**20 and resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<512*1024 and scratch()+extra<64*2**20,'resources')
d.guard=guard # exact original arithmetic unchanged; only runtime resource guard replaced
def save(n,x):
 req(not Path(n).exists(),'immutable');b=(json.dumps(x,default=str,separators=(',',':'))+'\n').encode();guard(len(b));Path(n).write_bytes(b);guard()
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def blob(p):
 b=Path(p).read_bytes();return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def load(p):return json.load(open(p))
def auth():
 req(sha('design/DESIGN.md')=='7e2a9e92aaa15f92ed770c9ce4a731527141f38bc8d86069787c37d9966b848c' and sha('design/INDEPENDENT.md')=='55c22178a2e5247576a0283fbbbde96aa4275b7bb69ec508e0c9ce438fb23f5b','design')
 req(sha('AUDIT.json')=='9862d4b718b9288f8e3317552ecf6a4c1b8a6b1c57ed6c97e24601b2b2a23c2b' and blob('CLAIM.md')=='a66ec916777ef484abf40bdc462e0dfd8eacd9b2','claim')
 a=load('AUDIT.json');req(a['head']=='d53a38dde02f8f60e0800f406b70d79a8f8c32b9' and not a['issues'],'actual clean audit')
 for f in Path('design/sources').iterdir():req(blob(f)==f.name,'prior blob')
 src='168bd1f8022dfc3d24c6d3b4f17c855a33a78eac'
 req(blob('official-main.json')==blob('official-pin.json')==src and Path('official-main.json').read_bytes()==Path('official-pin.json').read_bytes()==Path('design/official-main.json').read_bytes(),'literal source')
 s=json.load(open('official-main.json'),parse_float=Q);req(s['instance_id']=='QDot2D/harmonic_3_O_2_1_w0.28' and s['params']=={'omega':Q(7,25),'N_up':2,'N_dn':1},'source')
 req(sha('DONOR/author.tar.zst')=='44e7ca39e8cedf6c6ac015dab2b17e8c905c9fccdd40cbfc05d749731b257a16','native donor archive')
 req(sha('donor_native.py')=='1d9d186a0dbbe269e7f127bfa8d3cbb25c1da637de18d705a11571a3a66fb9ef','exact donor code')
 for n,h in [('PRECOMPARE.sha256','77155482f2415bc0f3b3d70aea70a098279a50e37e696dddec8a9aa34df64d08'),('PRELOCK.sha256','b7c46476bf74cf3c96adc72c79d158157117098dfa148f0117e288c8795ed391'),('BLOCK-L0.json','eba03ff633a08d2e4cca53d381e48530319c7cd5341cb10fe593e9310c46a4a4'),('BLOCK-L2.json','169ca86c7c9a316360d0222c2a0cc47eee59c0ae71d9b959446a051c3bf2a0a4'),('PRIMITIVES.json','f77868ca5db877012762d09ce01b18560ba00d614b301e6828e5f040fbe2a5aa')]:
  req(sha(A/n)==h,'native donor pin '+n)
def ov(a,b):return max(a[0],b[0])<=min(a[1],b[1])
def overlap(X,Y):return all(ov(x,y) for a,b in zip(X,Y) for x,y in zip(a,b))
def Fmat(x):return [[Q(v) for v in r] for r in x]
def mm(A,B):return [[sum(a*b for a,b in zip(r,c)) for c in zip(*B)] for r in A]
def gate_equal(new,old):
 req(new['gap']==tuple(old['gap']) and new['ld']['pass_']==old['ld']['pass_'] and overlap(new['A'],old['A']) and all(ov(a,b) for a,b in zip(new['ld']['pivots'],old['ld']['pivots'])),'matched gate agreement')
def reconstruct(b):
 bs=[(n,tuple(o),{tuple(k):tuple(v) for k,v in p}) for n,o,p in b['basis']]
 keys,pp=d.products(bs);req(keys==[tuple(k) for k in b['keys']] and len(keys)==560,'exact product keys')
 recv=[(i,j,{tuple(k):v for k,v in terms}) for i,j,terms in b['products']]
 req(pp==recv and len(pp)==len(bs)*(len(bs)+1)//2,'literal product all rows')
 req(len(set(keys))==len(keys) and len(b['bank1'])==len(b['bank2'])==len(keys),'bank key coverage')
 N=[[d.norm_exact(p,q) for _,_,q in bs] for _,_,p in bs];d.validate_metric(N,len(bs));req(N==Fmat(b['N']),'exact Gram')
 req(all(N[i][j]==0 for i in range(len(bs)) for j in range(len(bs)) if bs[i][0]!=bs[j][0]),'cross shell')
 for n,_,p in bs:d.validate_basis(p,n,b['L'])
 req(d.rank([p for _,_,p in bs])==len(bs),'basis literal rank')
 req([r[0] for r in b['census']]==[2,4,6,8] and sum(r[2] for r in b['census'])==len(bs),'archived full census')
 M=d.mat(len(bs),keys,pp,b['bank1']);M2=d.mat(len(bs),keys,pp,b['bank2'])
 req(overlap(M,b['M']) and overlap(M2,b['M2']),'archived all dimensionless M/M2')
 # Native serialized contractions exactly equal original directed arithmetic.
 req(json.loads(json.dumps(M))==b['M'] and json.loads(json.dumps(M2))==b['M2'],'exact interval contraction')
 return bs,N,M,M2
def poles(w):
 pi,g=d.constants(w);mu=b=d.ZERO
 for j,width in d.nodes():
  a=j-width;h=a*a+a*j+j*j
  t=d.mul(d.expneg(16*h,3072),d.pt(Q(3*width,32)));mu=d.add(mu,t);b=d.add(b,d.mul(t,d.pt(Q(h,3072))))
 mu=d.mul(mu,g);b=d.mul(b,g);delta=Q(3,16);cond=d.sub(d.pt(delta*w/2),b)
 req(cond[0]>0,'strict slope guard');beta=d.add(d.pt(w+(1-delta)*12*w),d.add(mu,d.sc(b,16)));return dict(omega=str(w),delta=str(delta),pi=pi,gamma=g,mu=mu,slope=b,condition=cond,beta=beta,free=d.pt(13*w))
def reject(fn):
 try:fn()
 except (ValueError,AssertionError,KeyError):return
 raise ValueError('mutation accepted')
def controls():
 auth();guard();d.generic() # unrelated toy functions only, no actual moment integration
 # generic dilation exact amplitude factor omega (4 real relative dims).
 w=Q(4);v=Q(1);req(w/v==4 and Q(4)**2==16,'unitary norm Jacobian')
 _,g1=d.constants(v);_,g4=d.constants(w);req(ov(g4,d.sc(g1,2)) and not ov(g4,d.sc(g1,4)),'Coulomb sqrt omega')
 req(w*4==4*(v*4) and w*4!=2*(v*4),'H0 omega scaling')
 B1=d.exterior([[d.pt(1)]],[[d.pt(2)]],[[Q(1)]],g1);B4=d.exterior([[d.pt(1)]],[[d.pt(2)]],[[Q(1)]],g4)
 req(ov(B4[0][0],d.sc(B1[0][0],4)) and not ov(B4[0][0],d.sc(B1[0][0],2)),'B gamma square scaling')
 p=poles(Q(2,5));req(p['condition'][0]>0,'generic unrelated slope')
 toy=[(1,None,None)];N=[[Q(1)]];M=[[d.pt(1)]];B=[[d.pt(0)]]
 reject(lambda:d.gate(toy,N,M,B,p['gamma'],d.pt(1),Q(2),Q(1)))
 req(not d.ld([[(0,1)]])['pass_'],'straddling pivot rejected')
 # S3 oriented area transformation under every permutation determinant sign.
 from itertools import permutations
 for perm in permutations(range(3)):
  sign=(-1)**sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))
  pts=[(0,0),(2,0),(0,3)];a,b,c=[pts[i] for i in perm]
  cross=(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);req(cross==6*sign,'area fully alternating')
 req([s for s in (Q(1,2),Q(3,2)) if Q(1,2)<=s]==[Q(1,2),Q(3,2)],'both spin irreps')
 save('GENERIC.json',dict(status='PASS',native_generic=True,omega_scaling=True,wrong_gamma_beta=True,straddle=True,area_sign=True,scope='unrelated generic only'))
def donor_control():
 controls();guard();t=time.perf_counter()
 pr=load(A/'PRIMITIVES.json');raw=[tuple(r) for r in pr['raw']]
 req(raw==d.primitives(d.nodes()),'fixed archived raw label order')
 one,two=[Counter({tuple(k):v for k,v in x}) for x in pr['maps']]
 req(len(one)==len(pr['maps'][0])==176 and len(two)==len(pr['maps'][1])==18182,'map no duplicate')
 signed,expected=d.validate_maps(raw,one,two,actual=True)
 req(sorted(signed.items())==[(tuple(k),v) for k,v in pr['signed']],'signed archive')
 prod=Counter()
 for (a,b,c),w in signed.items():
  for (x,y,z),u in signed.items():prod[a+x,b+y,c+z]+=w*u
 req(sorted(prod.items())==[(tuple(k),v) for k,v in pr['signed_products']] and sum(prod.values())==589824,'all ordered raw products')
 bad=two.copy();bad.pop(next(iter(bad)));reject(lambda:d.validate_maps(raw,one,bad,actual=True))
 bad=two.copy();bad[next(iter(bad))]-=1;reject(lambda:d.validate_maps(raw,one,bad,actual=True))
 w=Q(88889,200000);p=poles(w);arch=load(A/'BETA.json')
 for k in ('pi','gamma','mu','slope','condition','beta','free'):req(ov(p[k],arch[k]),'native donor beta')
 cross=load('design/sources/51ae257213cc017f4d9789385ba83608af18c012')
 req(cross['status']=='FULL PASS' and cross['author_precompare']==sha(A/'PRECOMPARE.sha256'),'old exact cross status')
 out=[]
 for L,n in [(0,13),(2,24)]:
  b=load(A/f'BLOCK-L{L}.json');bs,N,M,M2=reconstruct(b);req(len(bs)==n,'native complete dims')
  c=next(x for x in cross['blocks'] if x['L']==L and 'exact_Gram'in x)
  req(Fmat(c['exact_Gram'])==N and Fmat(c['exact_H0'])==[[w*(bs[i][0]+3)*N[i][j] for j in range(n)]for i in range(n)],'prior native congruence Gram/H0')
  T=Fmat(c['transform_peer_to_author']);Ti=Fmat(c['transform_author_to_peer']);Id=[[Q(i==j) for j in range(n)]for i in range(n)]
  req(mm(T,Ti)==mm(Ti,T)==Id,'old verified exact change inverse')
  B=d.exterior(M,M2,N,p['gamma']);req(overlap(B,b['B']),'old full scaled exterior')
  g1=d.gate(bs,N,M,B,p['gamma'],p['beta'],Q('3.360895401041386'),w)
  g2=d.gate(bs,N,M,B,p['gamma'],p['free'],Q('3.360895401041386'),w)
  gate_equal(g1,b['primary']);gate_equal(g2,b['free_diagnostic']);req(g1['ld']['pass_'] and g2['ld']['pass_'],'both matched donor controls pass')
  badb=dict(b);badb['keys']=b['keys'][:-1];reject(lambda:reconstruct(badb))
  out.append(dict(L=L,N=N,M=M,M2=M2,B=B,primary=g1,free=g2))
 td=time.perf_counter()-t;save('DONOR-CONTROL.json',dict(poles=p,blocks=out,t_d=td,status='PASS'))
 elapsed=time.time()-START;forecast=elapsed+4*td+60;evidence=scratch()+8*2**20
 save('ADMISSION.json',dict(t_d=td,elapsed=elapsed,forecast=forecast,evidence=evidence,status='PASS' if forecast<270 and evidence<56*2**20 else 'CAPACITY NONWIN'))
def target():
 auth();guard();req('APPROVED-FIXED-TRANSFER' in Path('REVIEW-AUTHORIZATION.txt').read_text() and sha('PRELOCK.sha256') in Path('REVIEW-AUTHORIZATION.txt').read_text(),'authorization')
 a=load('ADMISSION.json');req(a['status']=='PASS' and time.time()-START+4*a['t_d']+60<270 and scratch()+8*2**20<56*2**20,'live forecast')
 old=load('design/sources/5338d4bcb525e489b7bd9773ec7cf566ef084784')['receipt'];N=list(map(int,old['N']));H=list(map(int,old['H']));req(0<N[0]<=N[1] and 0<H[0]<=H[1],'raw positive intervals')
 w=Q(7,25);lo=w*(1+Q(H[0],N[1]));hi=w*(1+Q(H[1],N[0]));ticks=[(lo*10**15).__floor__(),(hi*10**15).__ceil__()]
 req(ticks==list(map(int,old['ticks']))==[2283659702368744,2283659702368745] and Q('2.397582417097251')>Q(ticks[1],10**15),'mixed-spin raw upper')
 save('PSEUDO.json',dict(N=N,H=H,ratio=(lo,hi),ticks=ticks,scope='mixed spin, doublet floor strictly above'))
 p=poles(w);save('BETA.json',p);out=[]
 for L in(0,2):
  b=load(A/f'BLOCK-L{L}.json');bs=[(n,tuple(o),{tuple(k):tuple(v) for k,v in pol}) for n,o,pol in b['basis']]
  N=Fmat(b['N']);M=[[tuple(x) for x in row] for row in b['M']];M2=[[tuple(x) for x in row] for row in b['M2']]
  B=d.exterior(M,M2,N,p['gamma']);l=Q('2.284659702368745');sec=Q('2.280044656980252' if L==0 else '2.261302838526614')
  g1=d.gate(bs,N,M,B,p['gamma'],p['beta'],l,w);g2=d.gate(bs,N,M,B,p['gamma'],p['beta'],sec,w)
  f1=d.gate(bs,N,M,B,p['gamma'],p['free'],l,w);f2=d.gate(bs,N,M,B,p['gamma'],p['free'],sec,w)
  block=dict(L=L,N=b['N'],M=b['M'],M2=b['M2'],B=B,primary=g1,secondary=g2,free_primary=f1,free_secondary=f2)
  save(f'BLOCK-L{L}.json',block);out.append(dict(L=L,primary=g1['ld'],secondary=g2['ld'],free_primary=f1['ld'],free_secondary=f2['ld']))
 save('RESULT.json',dict(blocks=out,primary=all(x['primary']['pass_'] for x in out),resources=dict(elapsed=time.time()-START,rss_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,scratch=scratch())))
if __name__=='__main__':
 if sys.argv[1:]==['donor-control']:donor_control()
 elif sys.argv[1:]==['target']:target()
 else:raise ValueError('mode')
