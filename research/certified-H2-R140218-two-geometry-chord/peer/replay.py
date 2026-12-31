from pathlib import Path
from fractions import Fraction as R
from decimal import Decimal
import csv,io,hashlib,json,resource,time,os,shutil,copy
p=Path(__file__).resolve().parent;ip=p/'inputs';t0=time.monotonic()
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def gsha(data):return hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()
def read(name):return (ip/name).read_bytes()
def mem():return int(next(x.split()[1]for x in open('/proc/meminfo')if x.startswith('MemAvailable:')))
def guard():assert mem()>=1048576 and time.monotonic()-t0<110
def exact_doc(data):
 return json.loads(data,parse_float=Decimal,parse_constant=lambda s:(_ for _ in ()).throw(ValueError(s)))
def metadata(d):
 assert isinstance(d,dict)
 assert d.get('model')=='Hchain' and d.get('lattice')=='chain' and d.get('boundary')=='O'
 assert type(d.get('n_sites')) is int and d['n_sites']==2
 q=d.get('params');assert type(q)is dict and q.get('basis')=='none'
 assert type(q.get('N_up'))is int and type(q.get('N_dn'))is int and q['N_up']==q['N_dn']==1
 x=q['R'];assert type(x) in (int,Decimal)
 val=R(x);assert val>0
 return val
def rejects(fn):
 try:fn()
 except (AssertionError,TypeError,ValueError):return True
 raise AssertionError('malformed input unexpectedly accepted')
def floor_ticks(x,scale=10**12):
 # exact divmod, nonnegative remainder for positive denominator; independent signed arithmetic.
 n,r=divmod(x.numerator*scale,x.denominator)
 assert 0<=r<x.denominator
 d=R(n,scale);assert d<=x<d+R(1,scale)
 return n,d
def main():
 os.sched_setaffinity(0,{2});resource.setrlimit(resource.RLIMIT_AS,(256*1024**2,256*1024**2))
 assert mem()>=2621440 and shutil.disk_usage(p).free>=128*1024**2
 assert sha(p/'DESIGN.md')=='0bbfe247ac29aaae8201c5d7759d3bc7bc662982e5ec817e0ba110f8858a7186'
 assert sha(p/'SHA256SUMS')=='f2ed5d7c63730fb00263a9a62c619c87f539b22433def29f1d82e1cdd99aefdb'
 for line in (p/'INPUTS.sha256').read_text().splitlines():
  h,f=line.split(maxsplit=1);assert sha(ip/f)==h
 # Explicit fixed expected Git object identities. Eleventh authenticated target independent manifest from pinned repo.
 pins={'source-a':'e9c58cb7f331dda7cbec8119559f5a449a1b4a91','source-b':'dafe8d464b069e7c3624cac6dd84a3ca989df737','source-target':'d2516e758a08f2b6894ea619d0bccc79d00ad937',
 'anchor-a-peer':'c69cb8073b4a12f43df3fb7760d203de3942abeb','anchor-b-peer':'bb426f43e693dd3f28d13244eeba93f699e01224','upper-target-peer':'c3d99ea54d71fb8226f216300303af0d7b17dd5a',
 'anchor-a-manifest':'00cd03fd00f165527e919ef4424a9678f8ceed65','anchor-b-manifest':'331c7f864cf0c498085f408681f36336fa5a68c1',
 'lower-ledger.csv':'7bcbbf44beb41d1b1c7ea91475fe3ce285ea2c1d','upper-ledger.md':'23b4ba4f3be5c253e29f95dc12590b8877e2405d',
 'upper-target-manifest':gsha(read('upper-target-manifest'))}
 # Eleventh expected independently authenticated against Git object below.
 assert pins['upper-target-manifest']==(p/'UPPER_TARGET_MANIFEST.gitsha').read_text().strip()
 for k,v in pins.items():assert gsha(read(k))==v
 sa,sb,ss=(exact_doc(read('source-'+k))for k in ('a','b','target'))
 ra,rb,rr=map(metadata,(sa,sb,ss))
 assert (ra,rb,rr)==(R(7,5),R(10),R(1402176784427276,10**15)) and ra<rr<rb
 controls={}
 for fld,val in [('N_up',True),('N_up','1'),('N_dn',1.0),('R',True),('R','1.402176784427276'),('R',None),('R',-2),('basis',None)]:
  q=copy.deepcopy(ss);q['params'][fld]=val;controls[f'{fld}:{val!r}']=rejects(lambda:metadata(q))
 for fld,val in [('n_sites',True),('n_sites','2'),('boundary','P'),('lattice','square')]:
  q=copy.deepcopy(ss);q[fld]=val;controls[f'{fld}:{val!r}']=rejects(lambda:metadata(q))
 controls['nonfinite-json']=rejects(lambda:exact_doc(b'{"R":NaN}'))
 assert floor_ticks(R(-1,3),10)==(-4,R(-2,5)) and floor_ticks(R(1,3),10)==(3,R(3,10)) and floor_ticks(R(-2,5),10)==(-4,R(-2,5))
 ma=exact_doc(read('anchor-a-manifest'));mb=exact_doc(read('anchor-b-manifest'));mt=exact_doc(read('upper-target-manifest'))
 assert ma['note']==pins['anchor-a-peer'] and ma['source']==pins['source-a'] and mb['audit']==pins['anchor-b-peer']
 assert pins['upper-target-peer'] in mt.values() or pins['upper-target-peer'] in str(mt)
 aa=read('anchor-a-peer').decode();bb=read('anchor-b-peer').decode();cc=read('upper-target-peer').decode()
 # These are checks on provenance witnesses in addition to detailed prospective review in REVIEW.md.
 assert all(s in aa for s in ('FULL PASS','unique singlet even ground','nuclear+5/7 once','−1.236799270552'))
 assert all(s in bb for s in ('unique','both-even projected Temple','nuclear .1','−1.000045900315'))
 assert all(s in cc for s in ('119','+1/R nuclear once','−1.174194575865','full'))
 lo=list(csv.reader(io.StringIO(read('lower-ledger.csv').decode())))
 arow=next(r for r in lo if r and r[0]==sa['instance_id']);brow=next(r for r in lo if r and r[0]==sb['instance_id'])
 assert not any(r and r[0]==ss['instance_id']for r in lo)
 la,lb=R(arow[2]),R(brow[2]);assert (la,lb)==(R('-1.236799270552'),R('-1.000045900315'))
 assert R(arow[1])*2==la and R(brow[1])*2==lb
 upper=[r for r in read('upper-ledger.md').decode().splitlines()if r.startswith('| Hchain/chain_2_O_R1.40218_none |')]
 assert len(upper)==1 and '−1.174194575865 Ha total' in upper[0]
 u=R('-1.174194575865')
 guard()
 # Independent direct physical-H Cramer solve. For dimensionless test function, physical H coefficients are
 # (R^-2,R^-1). Solve gamma * (Ra^-2,Ra^-1) + delta * (Rb^-2,Rb^-1) = (R^-2,R^-1).
 a11,a12,a21,a22=1/ra**2,1/rb**2,1/ra,1/rb
 y1,y2=1/rr**2,1/rr
 det=a11*a22-a12*a21
 gamma=(y1*a22-a12*y2)/det
 delta=(a11*y2-y1*a21)/det
 assert gamma>0 and delta>0
 assert a11*gamma+a12*delta==y1 and a21*gamma+a22*delta==y2
 # This is the same lower statement without evaluating a numerical λ-interpolation as the source of the result.
 exact=gamma*la+delta*lb
 n,L=floor_ticks(exact);width=u-L
 theta=gamma*rr/ra;eta=delta*rr/rb
 assert 0<theta<1 and 0<eta<1 and theta+eta==1
 assert theta/ra+eta/rb==1/rr
 assert L<=u and width>=0
 status='PASS' if L>=R(-5,4) and width<=R(2,25) else 'NONWIN'
 guard()
 vals={'status':status,'pins':pins,'ra':str(ra),'rb':str(rb),'r':str(rr),'gamma':str(gamma),'delta':str(delta),
 'theta':str(theta),'eta':str(eta),'det':str(det),'kinetic_identity':str(y1),'coulomb_identity':str(y2),
 'donor_a':str(la),'donor_b':str(lb),'literal_exact_chord_total':str(exact),'literal_lower_total':str(L),
 'lower_total_ticks':n,'literal_lower_per_electron':str(L/2),'literal_upper_total':str(u),'interval_width':str(width),
 'interval_width_ticks':int(width*10**12),'gate_lower':L>=R(-5,4),'gate_width':width<=R(2,25),
 'controls':controls,'lower_rows':[arow,brow],'upper_row':upper[0],
 'elapsed':time.monotonic()-t0,'rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
 (p/'independent-result.json').write_text(json.dumps(vals,indent=2,sort_keys=True)+'\n')
 print(status,str(L),str(width))
if __name__=='__main__':main()
