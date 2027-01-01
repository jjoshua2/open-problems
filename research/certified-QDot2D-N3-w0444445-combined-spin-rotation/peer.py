# Portable copy: only source repository directory and replay deadline parameterized. Original frozen SHA256 4501e2eef6ab795690a2d6fd4caede8ede7c99f3dadbfb15f158e00ee0ee8bf1.
import sys,os,time,resource,json,hashlib,subprocess
from fractions import Fraction as F
from datetime import datetime
DEADLINE=time.time()+300 # portable replay; original cutoff 2027-01-01T03:50:30Z
CAP=134217728
REPO=os.environ.get("QDOT_PINNED_REPO", ".")
SOURCE="26458c49d65b292ee3d36161c95946705406d585"
ROT="098ce2865d6df561720f613edd6bffcd4b907de8"
FULL="0f056a44aabb0f5e81815566bab87526fc3bd9fe"
PINS=[SOURCE,ROT,FULL,"45435b74892dce0b5b376646b8db7b64df4d79b2","bd1db99304c900734d884cb9a7b82e39264d2f7f","87a29b24e0339ab81eb8e13b5e7fa86781b43787","51ae257213cc017f4d9789385ba83608af18c012","228ede257e69de23b78e62cd9167ff4f4b8e0ef3","80da5e74c6933a3c59951c0598be312567ed1218","b8e0f887c13568ac10d4f4886d7b1419bcb21d2f","c95dad32b2c9c5d4f56b45f1d8ee54cefaec16ae"]
def guard():
 assert time.time()<DEADLINE
 assert len(os.sched_getaffinity(0))==1
 assert resource.getrlimit(resource.RLIMIT_AS)==(CAP,CAP)
 assert max(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)*1024<CAP
def verify(b,sha):
 assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==sha
 return b
def read(sha):
 guard()
 env=dict(os.environ,GIT_NO_LAZY_FETCH="1",GIT_OPTIONAL_LOCKS="0")
 b=subprocess.check_output(["git","-C",REPO,"cat-file","blob",sha],env=env,timeout=10)
 return verify(b,sha)
def inputs():
 return {x:hashlib.sha256(read(x)).hexdigest() for x in PINS}
def reject(fn):
 try:fn()
 except (AssertionError,ValueError):return True
 return False
def projections(S):
 assert S in (F(1,2),F(3,2))
 return tuple(-S+i for i in range(int(2*S)+1))
def spin_shift_min(h):
 return min(-h*m for S in (F(1,2),F(3,2)) for m in projections(S))
def margins(omega,U0,delta,a,b,m_low=5,spinmax=F(3,2)):
 assert omega>0 and 0<a<omega and b>0 and m_low==5 and spinmax==F(3,2)
 max_M=max(abs(m) for S in (F(1,2),F(3,2)) for m in projections(S))
 assert max_M==spinmax
 low=delta-(m_low+1)*a-(spinmax+F(1,2))*b
 m_high=m_low+1
 high=omega*(3+m_high)-m_high*a+spin_shift_min(b)-(U0+a+b/2)
 slope=omega-a
 assert slope>0
 return low,high,slope
def descendants(O,h):
 assert O and h
 states=[(L,M,-O*L-h*M) for L in (-1,1) for M in projections(F(1,2))]
 emin=min(x[2] for x in states)
 out=sorted((e-emin,L,M) for L,M,e in states)
 a,b=abs(O),abs(h)
 assert sorted(x[0] for x in out)==sorted([F(0),b,2*a,2*a+b])
 assert out[0][1]==(1 if O>0 else -1) and out[0][2]==F(1 if h>0 else -1,2)
 assert sum(x[0]==0 for x in out)==1
 assert out[1][0]==min(b,2*a)
 assert sum(x[0]==out[1][0] for x in out)==(2 if b==2*a else 1)
 return out
def sx_weight_squared(S,M,L,targetM,targetL):
 assert M in projections(S) and targetM in projections(S)
 if L!=targetL:return F(0)
 if targetM==M+1:return (S*(S+1)-M*(M+1))/4
 if targetM==M-1:return (S*(S+1)-M*(M-1))/4
 return F(0)
def response(O,h):
 states=descendants(O,h);_,L,M=states[0]
 weights=[(gap,sx_weight_squared(F(1,2),M,L,Tm,Tl)) for gap,Tl,Tm in states]
 assert sum(w for gap,w in weights)==F(1,4)
 assert [(gap,w) for gap,w in weights if w]!=[] and [(gap,w) for gap,w in weights if w]==[(abs(h),F(1,4))]
 assert weights[0][1]==0
 first=states[1][0]
 bright=sum(w for g,w in weights if g==first)
 assert bright==(F(1,4) if abs(h)<=2*abs(O) else 0)
 return {"gap":str(first),"count":sum(g==first for g,L,M in states),"first_spin_weight":str(bright),"spin_line":str(abs(h))}
def check_source(s,w):
 assert s["model"]=="QDot2D" and s["lattice"]=="harmonic" and s["boundary"]=="O" and s["n_sites"]==3
 assert s["params"]=={"omega":w,"N_up":2,"N_dn":1}
def bind_latest(tag):
 assert tag==FULL

def generic():
 assert reject(lambda:verify(b"bad",SOURCE))
 bind_latest(FULL);assert reject(lambda:bind_latest(ROT))
 toy={"model":"QDot2D","lattice":"harmonic","boundary":"O","n_sites":3,"params":{"omega":F(2),"N_up":2,"N_dn":1}}
 check_source(toy,F(2));assert reject(lambda:check_source(toy,F(3)))
 assert projections(F(1,2))==(F(-1,2),F(1,2)) and len(projections(F(3,2)))==4
 assert spin_shift_min(F(2))==spin_shift_min(F(-2))==-3
 assert spin_shift_min(F(2))!=-1
 # unrelated corner exact low-tail/high-tail guards and slope; deliberately poor gap and wrong spin/large angular split.
 w=F(2);U0=F(7);delta=F(3);a=F(1,5);b=F(1,2)
 lo,hi,slope=margins(w,U0,delta,a,b)
 assert (lo,hi,slope)==(F(4,5),F(43,5),F(9,5))
 assert margins(w,U0,F(1),a,b)[0]<0
 assert reject(lambda:margins(w,U0,delta,a,b,6))
 assert reject(lambda:margins(w,U0,delta,a,b,spinmax=F(1,2)))
 assert reject(lambda:margins(w,U0,delta,w,b))
 for m in (6,7,9,100):
  assert w*(3+m)-a*m+spin_shift_min(b)-(U0+a+b/2)==hi+(m-6)*slope
 assert reject(lambda:response(F(0),F(1))) and reject(lambda:response(F(1),F(0)))
 examples={}
 for sr in (-1,1):
  for ss in (-1,1):
   for h in (F(1,3),F(2,3),F(1)):
    ans=response(sr*F(1,3),ss*h)
    examples[str((sr,ss,h))]=ans
 # Pauli has weight1, not total Sx; fixed M-only would miss the spin line.
 assert sx_weight_squared(F(1,2),F(1,2),1,F(-1,2),1)==F(1,4) and F(1,4)!=1
 assert sx_weight_squared(F(1,2),F(1,2),1,F(-1,2),-1)==0
 return {"pins":inputs(),"generic_cases":examples,"negatives":["wrong_source","fixed_M_or_missing_S3/2","wrong_angular_split","old_weaker_gap","unstable_oscillator","nonzero_axis","Pauli_normalization","wrong_L_flip"],"target_evaluated":False}
def actual():
 p=inputs()
 bind_latest(FULL)
 s=json.loads(read(SOURCE),parse_float=F)
 w=F(88889,200000);check_source(s,w)
 rot=read(ROT).decode();new=read(FULL).decode(); mult=read("b8e0f887c13568ac10d4f4886d7b1419bcb21d2f").decode()
 assert "exactly4 full-spin angular ground vectors" in mult and "3.244759102854653" in mult
 assert "3.244759102854653" in rot and "full spin dimension4" in rot
 assert ".107026071408189,.240384663041386" in new and "four full spin-angular states" in new
 assert hashlib.sha256(read("45435b74892dce0b5b376646b8db7b64df4d79b2")).hexdigest()=="bd904e9e47d2410b2461dfc22978e415b0973b6203ff016b3e7692e9641a9e06"
 D=F("0.107026071408189");U0=F("3.244759102854653")
 a=F(".010");b=F(".020")
 low,high,slope=margins(w,U0,D,a,b)
 # symbolic response validated generically, no target field sweep;
 # locked corner exact degeneracy by b=2a, total Sx algebra.
 assert b==2*a and sx_weight_squared(F(1,2),F(1,2),1,F(-1,2),1)==F(1,4)
 assert sx_weight_squared(F(1,2),F(1,2),1,F(-1,2),-1)==0
 return {"pins":p,"omega":str(w),"ground_upper":str(U0),"gap_lower":str(D),"a_max":str(a),"b_max":str(b),"low_angular_margin":str(low),"high_angular_margin":str(high),"tail_slope":str(slope),"low_gate":low>=F(".005"),"high_gate":high>=F(".60"),"positive_tail":slope>0,"Sx_weight":"1/4","line":"|h|","gaps":["0","b","2a","b+2a"],"first_gap":"min(b,2a)","first_multiplicity":"2 iff b=2a; otherwise 1","highest_descendant":"E0+a+b/2","ground":"E0-a-b/2","scope":"auxiliary full N3; nonzero fields only; no physical magnetic or other probe claim"}
guard();t=time.monotonic()
if sys.argv[1:]==["generic"]:r=generic()
elif sys.argv[1:]==["actual","ROOT-AUTHORIZED-FROZEN-PRELOCK"]:r=actual()
else:raise ValueError("mode")
guard();r.update(AS=resource.getrlimit(resource.RLIMIT_AS),affinity=sorted(os.sched_getaffinity(0)),RSS_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,childrenRSS_KiB=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,elapsed_seconds=time.monotonic()-t)
print(json.dumps(r,sort_keys=True))
