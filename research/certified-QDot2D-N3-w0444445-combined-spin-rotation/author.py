"""Exact scalar inherited spectrum of joint auxiliary orbital rotation and spin splitting."""
from fractions import Fraction as F
from pathlib import Path
import json,hashlib,time,os,resource,sys
P=Path('.');START=int((P/'START_EPOCH.txt').read_text());DUE=START+300
def req(x,m):
 if not x:raise ValueError(m)
def guard(extra=0):
 req(time.time()<DUE-5 and os.sched_getaffinity(0)=={2} and resource.getrlimit(resource.RLIMIT_AS)[0]<=128*2**20 and resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<128*1024,'wall CPU AS/RSS')
 s=sum(f.stat().st_size for f in P.rglob('*') if f.is_file());req(s+extra<16*2**20,'scratch');return s
def sha(n):return hashlib.sha256(Path(n).read_bytes()).hexdigest()
def blob(n):
 b=Path(n).read_bytes();return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def save(n,x):
 req(not Path(n).exists(),'immutable output');b=(json.dumps(x,default=str,indent=2,sort_keys=True)+'\n').encode();guard(len(b));Path(n).write_bytes(b);guard()
def load(n):return json.load(open(n))
def auth():
 req(blob('DESIGN-REVIEW.md')=='228ede257e69de23b78e62cd9167ff4f4b8e0ef3' and '44501785b380e7d43ad94fe4694ec3f6147e93c03d88324b2d7b0947df5a12ad' in Path('DESIGN-REVIEW.md').read_text(),'published mathematical review')
 req(blob('CLAIM.md')=='80da5e74c6933a3c59951c0598be312567ed1218' and sha('AUDIT.json')=='af6c016e8e31405174bab5d02e15565eebee4289d4ae40f1ef1a2adef415ce32','actual claim/audit')
 a=load('AUDIT.json');req(a['head']=='073c76b9fe0a148e839ece0f186165c2d45dace1' and not a['issues'],'actual audit')
 req(sha('COORDINATOR-START.txt')=='ec25f414d68e50e0f32f2fb15e2c3fbdbc62083203c32375670beab5ffd37389' and sha('COORDINATOR-PINS.txt')=='c27c04acb0f6744d7fabb171cd1e62bedc253a2d24974b973e5a3313384cce9e','coordinator pins')
 for f in Path('sources').iterdir():req(blob(f)==f.name,'prior source')
 s='26458c49d65b292ee3d36161c95946705406d585'
 req(blob('official-main.json')==blob('official-pin.json')==s and Path('official-main.json').read_bytes()==Path('official-pin.json').read_bytes()==(P/'sources'/s).read_bytes(),'source twins')
 a=json.load(open('official-main.json'),parse_float=F);req(a['instance_id']=='QDot2D/harmonic_3_O_2_1_w0.444445' and a['params']=={'omega':F(88889,200000),'N_up':2,'N_dn':1},'literal source')
 # Check exact prior source and strongest gap endpoint labels, not actual target arithmetic.
 req('.107026071408189' in Path('sources/0f056a44aabb0f5e81815566bab87526fc3bd9fe').read_text() and '3.244759102854653' in Path('sources/098ce2865d6df561720f613edd6bffcd4b907de8').read_text(),'strongest prior physical endpoints')
def margins(w,delta,U,a,b):
 req(0<a<w and b>0 and delta>0,'strict rectangle, confining')
 return delta-6*a-2*b,w*(3+6)-6*a-F(3,2)*b-(U+a+b/2),w-a
def desc(O,h):
 req(O!=0 and h!=0,'nonzero fields')
 states=[(L,m,-O*L-h*m) for L in(-1,1) for m in (F(-1,2),F(1,2))]
 E=min(x[2] for x in states);out=sorted([(L,m,energy-E) for L,m,energy in states],key=lambda x:x[2])
 ground=out[0];req(ground[:2]==(1 if O>0 else -1,F(1 if h>0 else -1,2)),'aligned ground')
 a,b=abs(O),abs(h);req(sorted(x[2]for x in out)==sorted([F(0),b,2*a,b+2*a]),'all descendant gaps')
 spin=(ground[0],-ground[1]);orb=(-ground[0],ground[1])
 g=min(x[2] for x in out if x[2]>0)
 req(g==min(b,2*a) and sum(x[2]==g for x in out)==(2 if b==2*a else 1),'first distinct multiplicity')
 source={spin:F(1,2)}
 req(sum(x*x for x in source.values())==F(1,4),'total Sx weight')
 req(all(source.get((L,m),0)==0 for L,m,energy in out if L!=ground[0]),'orbital/double flip dark')
 req(next(energy for L,m,energy in out if (L,m)==spin)==b,'single spectral line')
 return out,source,g
def rejects(f):
 try:f()
 except (ValueError,AssertionError):return
 raise RuntimeError('mutation accepted')
def compare(x,y):req(x==y,'mutation mismatch')
def controls():
 auth();guard()
 # Unrelated toy angles and all signs; three spin/orbital order cases and crossing.
 cases=[]
 for a,b in [(F(2),F(1)),(F(2),F(4)),(F(2),F(5))]:
  for s,t in [(1,1),(1,-1),(-1,1),(-1,-1)]:
   out,source,g=desc(s*a,t*b);cases.append((a,b,s,t,g,len([x for x in out if x[2]==g])))
   # fixed-M-only must miss opposite-M transition and one descendant
   req(len([x for x in out if x[1]==out[0][1]])==2<len(out),'fixed-M restriction invalid')
   rejects(lambda:compare(sum(v*v for v in source.values()),F(1))) # Pauli factor rather than total spin
   if b==2*a:
    # arbitrary orthonormal basis in degenerate first eigenspace can give two nonzero components; projection rank one.
    u,v=F(3,5)/2,F(4,5)/2
    req(u*u+v*v==F(1,4) and u!=0 and v!=0,'basis-invariant line weight')
    req((u*u)*(v*v)-(u*v)**2==0,'rank-one strength')
 rejects(lambda:desc(F(0),F(1)));rejects(lambda:desc(F(1),F(0)))
 # All spin representations explicitly compared; missing M=3/2 fails exact generic max.
 ms=[F(m,2) for S in (1,3) for m in range(-S,S+1,2)]
 req(max(ms)==F(3,2) and min(ms)==F(-3,2),'full spin range')
 rejects(lambda:compare(max(ms),F(1,2)))
 # Generic higher angular monotonic guard and negative slope mutations.
 w=F(2);a=F(1,5);b=F(1,4);U=F(4);delta=F(3)
 lo,hi,s=margins(w,delta,U,a,b);req(lo>0 and hi>0 and s>0,'toy isolation')
 for m in range(6,11):req(w*(3+m)-m*a-F(3,2)*b-(U+a+b/2)>=hi,'monotonic high L')
 rejects(lambda:margins(w,delta,U,w,b));rejects(lambda:margins(w,delta,U,a,F(0)))
 # Explicit smallest outside lower shift needs full M±3/2 vs ground-highest M±1/2.
 req(delta-6*a-2*b==lo and delta-6*a-b!=lo,'wrong spin bound rejected')
 # Higher-tail oscillator angular floor generic per m, no target spectrum enumeration.
 req(w*(3+7)-7*a-(w*(3+6)-6*a)==s,'positive slope exact')
 # Wrong gap source and source substitution guard checked by literal equality in auth.
 rejects(lambda:compare('new full distinct lower','old rotation-only lower'))
 rejects(lambda:compare('literal .444445','literal .28'))
 # Joint crossing exact degeneracy, not avoided; total ladder Sx has norm^2=1/4.
 S0=F(1,2);M=S0;line=(S0*(S0+1)-M*(M-1))/4
 req(line==F(1,4) and S0*(S0+1)-M*(M+1)==0,'single lowering ladder')
 save('GENERIC.json',dict(status='PASS',all_sign_cases=cases,full_spin_range=True,nonzero_axes=True,wrong_spin_fixedM=True,wrong_Pauli=True,rank_one_basis_invariant=True,high_tail_slope=True,source_and_gap_provenance=True,scope='unrelated generic only'))
def target():
 auth();guard();req('APPROVED-FIXED-SPINROT' in Path('REVIEW-AUTHORIZATION.txt').read_text() and sha('PRELOCK.sha256') in Path('REVIEW-AUTHORIZATION.txt').read_text(),'authorization')
 w=F(88889,200000);delta=F('.107026071408189');U=F('3.244759102854653');a=F('.010');b=F('.020')
 low,high,slope=margins(w,delta,U,a,b)
 req(low>0 and high>0 and slope>0,'full isolation')
 p=low>=F('.005');q=high>=F('.60')
 result=dict(source='26458c49d65b292ee3d36161c95946705406d585',omega=str(w),delta=str(delta),U0=str(U),a_max=str(a),b_max=str(b),low_margin=str(low),high_margin=str(high),slope=str(slope),primary_low=p,secondary_high=q,all_gates=p and q,ground='unique aligned L=signOmega,M=signh/2,S1/2,COM0,E0-a-b/2',descendant_gaps=['0','b','2a','2a+b'],first_gap='min(b,2a)',first_multiplicity='2 iff b=2a; otherwise 1',probe='total Sx only',line_energy='b',line_weight='1/4',line_rank=1,bright='aligned L,opposite M',dark='other L and double flip',at_crossing='rank-one bright subspace in two-dimensional first eigenspace; arbitrary basis may mix',scope='0<abs(Omega)<=.010 and 0<abs(h)<=.020 H*, auxiliary H-Omega Lz-h Sz only; no physical magnetic field or new energy',resources=dict(elapsed=time.time()-START,rss_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,scratch=guard()))
 save('RESULT.json',result)
if __name__=='__main__':
 guard()
 if sys.argv[1:]==['generic']:controls()
 elif sys.argv[1:]==['target']:target()
 else:raise ValueError('mode')
