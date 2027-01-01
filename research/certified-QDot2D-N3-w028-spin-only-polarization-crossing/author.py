"""Exact source-matched retrospective N3 .28 spin-only polarization; no new integrals."""
from fractions import Fraction as F
import json,hashlib,os,sys,time,resource
from pathlib import Path
P=Path('.');START=int((P/'START_EPOCH.txt').read_text());DUE=START+300
def req(x,m):
 if not x:raise ValueError(m)
def guard(extra=0):
 req(time.time()<DUE-5,'absolute wall')
 req(os.sched_getaffinity(0)=={2} and resource.getrlimit(resource.RLIMIT_AS)[0]<=128*2**20 and resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<128*1024,'CPU/AS/RSS')
 s=sum(f.stat().st_size for f in P.rglob('*') if f.is_file());req(s+extra<16*2**20,'aggregate scratch');return s
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def blob(p):
 b=Path(p).read_bytes();return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def write(n,x):
 req(not Path(n).exists(),'immutable output');b=(json.dumps(x,default=str,indent=2,sort_keys=True)+'\n').encode();guard(len(b));Path(n).write_bytes(b);guard()
def auth():
 req(sha('design/N3-DESIGN.md')=='e936fb33d40d7df9a085789ae1c67bdfb80434b9cab572763355bee245a7f4d9' and sha('design/INDEPENDENT.md')=='e315070546d82bbca40590153ca7d74c3c28a925570670c7d2a31c86061e79c8','design')
 req(sha('AUDIT.json')=='55f3093d210f99a62e1c285345531a5bc62931624c440d9505198e4e2111b723' and blob('CLAIM.md')=='f1e97e31875577ff5fcb328630fc96de47f163c6','actual claim/audit')
 a=json.load(open('AUDIT.json'));req(a['head']=='1ff0562e35d1e63f2e9b460a41097be280259d33' and not a['issues'],'actual audit')
 req(Path('INDEX.txt').read_text().splitlines()[0]=='1ff0562e35d1e63f2e9b460a41097be280259d33','actual index')
 for f in Path('sources').iterdir():req(blob(f)==f.name,'prior source '+f.name)
 src='168bd1f8022dfc3d24c6d3b4f17c855a33a78eac'
 receipt=json.load(open('SOURCE-RECEIPT.json'))
 req(receipt['main_sha']==receipt['pin_sha']==src and receipt['pin']=='8f93cdc52874c5da118c520485f6ce9b5d2eda16','observed official source twins')
 req(blob('official-main.json')==blob('official-pin.json')==src and Path('official-main.json').read_bytes()==Path('official-pin.json').read_bytes()==(Path('sources')/src).read_bytes(),'literal source twins')
 s=json.load(open('official-main.json'),parse_float=F);req(s['instance_id']=='QDot2D/harmonic_3_O_2_1_w0.28' and s['params']=={'omega':F(7,25),'N_up':2,'N_dn':1},'literal source fields')
def ratio(omega,N,H):
 req(omega>0 and len(N)==len(H)==2 and 0<N[0]<=N[1] and 0<H[0]<=H[1],'positive common scale intervals')
 return omega*(1+F(H[0],N[1])),omega*(1+F(H[1],N[0]))
def to_ticks(x,k=15):
 s=10**k;return [x[0].numerator*s//x[0].denominator,-(-x[1].numerator*s//x[1].denominator)]
def quartet_extract(pseudoU,doublet_floor,full_domain):
 req(full_domain and doublet_floor>pseudoU,'must be complete true S1/2 odd-L0 floor above pseudo')
 return pseudoU
def branches(E0,EQ,h):
 req(EQ>E0,'positive crossing')
 return [E0-abs(h)/2,EQ-3*abs(h)/2]
def explicit(E0,EQ,h):
 # one label per spatial irrep copy of each projection
 levels=[(E0-h*F(m,2),F(m,2),L) for m in(-1,1) for L in(-1,1)]
 levels += [(EQ-h*F(m,2),F(m,2),0) for m in(-3,-1,1,3)]
 en=min(e for e,m,L in levels);return en,[(m,L) for e,m,L in levels if e==en]
def reject(f):
 try:f()
 except (ValueError,AssertionError):return
 raise ValueError('mutation accepted')
def controls():
 auth();guard()
 # Non-target generic rational exact quotient, reject inverted endpoints and bad norm.
 N=(3,5);H=(7,11);x=ratio(F(2,3),N,H);req(x==(F(8,5),F(28,9)),'generic opposite endpoints')
 req(to_ticks((F(1,3),F(2,3)),2)==[33,67],'outward ticks')
 reject(lambda:ratio(F(2,3),(0,5),H))
 reject(lambda:ratio(F(2,3),(5,3),H))
 req(ratio(F(2,3),H,N)!=x,'swapped ratio')
 req(quartet_extract(F(4),F(5),True)==4,'generic spin extraction')
 reject(lambda:quartet_extract(F(4),F(5),False));reject(lambda:quartet_extract(F(4),F(4),True))
 # Generic exact all-M branches at negative, zero, crossing and above; actual fixed-M-only invalid.
 E0,EQ=F(3),F(5)
 for h in map(F,[-3,-2,-1,0,1,2,3]):
  e,st=explicit(E0,EQ,h);req(e==min(branches(E0,EQ,h)),'exact min')
  req(len(st)==(4 if not h else 3 if abs(h)==2 else 2 if abs(h)<2 else 1),'generic multiplicity')
  en,sn=explicit(E0,EQ,-h);req(en==e and sorted(sn)==sorted((-m,L) for m,L in st),'spin reflection')
 e,st=explicit(E0,EQ,F(3));req(e!=min(E0-F(3,2),EQ-F(3,2)),'fixed-M common shift rejected')
 req(e!=min(E0-F(3,4),EQ-F(9,4)),'factor h/2 rejected')
 reject(lambda:branches(EQ,E0,F(1)))
 req(explicit(E0,EQ,F(0))[0]==E0 and len(explicit(E0,EQ,F(0))[1])==4,'zero-field degeneracy not first gap')
 write('GENERIC.json',dict(ratio='PASS opposite endpoints, malformed N, swap, outward ticks',mixed_spin='PASS full domain strict floor, finite comparator rejected',field='PASS all projections, both signs, multiplicity, fixed M and half-factor mutation',scope='unrelated toy only'))
def target():
 auth();guard();req('APPROVED-FIXED-SPIN' in Path('REVIEW-AUTHORIZATION.txt').read_text() and sha('PRELOCK.sha256') in Path('REVIEW-AUTHORIZATION.txt').read_text(),'authorization')
 p=json.load(open('sources/62ea439f9bf841162a1b34af64190448fd02da24'))
 req((p['n'],p['count'],p['primitive'])==(74,2775,8310),'prior pseudo exact receipt')
 req(type(p['scale'])is str and int(p['scale'])>0 and str(int(p['scale']))==p['scale'],'positive common scale')
 def integers(v):
  req(type(v)is list and len(v)==2 and all(type(s)is str and str(int(s))==s for s in v),'literal integer endpoints')
  return list(map(int,v))
 N,H=integers(p['N']),integers(p['H']);x=ratio(F(7,25),N,H);ticks=to_ticks(x)
 req(ticks==integers(p['ticks'])==[2283659702368744,2283659702368745],'prior raw directed ticks')
 L0,U0=F('2.1496106'),F('2.232169955439544');LQ,oldUQ=F('2.276392075773553'),F('2.394787256593482')
 m4,second=F('2.397582417097251'),F('2.579563529780002')
 req(m4>oldUQ and second>oldUQ and LQ>U0,'prior quartet spatial simplicity and ground strict')
 UQ=quartet_extract(F(ticks[1],10**15),m4,True)
 req(UQ>=LQ,'consistent quartet interval')
 # Source-authenticated prior proof covers spin/COM and orbital support. Raw pseudo can be mixed.
 lower=LQ-U0;upper=UQ-L0;old_upper=oldUQ-L0;req(0<lower<=upper,'strict unique crossing')
 low_h,high_h=F('.040'),F('.150');low_sep=lower-low_h;high_sep=high_h-upper
 gain=oldUQ-UQ;g1=gain>=F('.100');g2=low_sep>=F('.001') and high_sep>=F('.001')
 res=dict(scope='auxiliary H-h Sz only, full fixed N3, no physical magnetic field or zero-field first spin inference',N=N,H=H,scale=p['scale'],ratio=list(map(str,x)),ticks=ticks,ground=[str(L0),str(U0)],quartet=[str(LQ),str(UQ)],prior_quartet_upper=str(oldUQ),gain=str(gain),crossing=[str(lower),str(upper)],old_crossing=[str(lower),str(old_upper)],width=str(upper-lower),old_width=str(old_upper-lower),low_h=str(low_h),high_h=str(high_h),low_separation=str(low_sep),high_separation=str(high_sep),primary=g1,secondary=g2,ground_multiplicity={'zero':4,'nonzero_below':2,'at_crossing':3,'above':1},ground_projection={'nonzero_below':'sign(h)/2','above':'3sign(h)/2','at_crossing':'convex interval'},resources=dict(elapsed=time.time()-START,rss_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
 write('RESULT.json',res)
if __name__=='__main__':
 guard()
 if sys.argv[1:]==['generic']:controls()
 elif sys.argv[1:]==['target']:target()
 else:raise ValueError('mode')
