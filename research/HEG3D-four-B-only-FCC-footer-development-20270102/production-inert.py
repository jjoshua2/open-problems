#!/usr/bin/env python3
"""HEG3D-four B independent primitive/ordered autocorrelation and directed decimal-grid Ewald; hard-disabled."""
import argparse,collections,csv,hashlib,io,itertools,json,os,re,resource,shutil,stat,sys,time
from pathlib import Path
from decimal import Decimal
from fractions import Fraction as F
CLAIM='e332a04eb0b475ffd5ab00f0c2ed650de15419bf';CG='ce65e3c8566bc79ee71f0da817e98faf1553347b';CS='0b36a82ccdf99833817a39403b2409463031bfc3ffb9969d3d5e2ab867c48072';AUD='5d2b7822b6d586b08d2c17be6f8023ba7c46d00cf134c6aae76a3372a199aa71'
LO='e62e795968c0c28c730a4c78d1324512d4bb8c86';UP='cbe5e9d31b0d2f0a95396095e96d489dfbf47b3a';RG='205e4f47964f390648b219da118705504f92b896';HF='531d01dbb7116079a13a078ebe6e902175d59ad0';CONT='e02eb132b4e63d4aac9c431750c3520a491c13d3'
MAN='919a80b18c1e53ff0a3635dd7989eccafa8fa2de15a65dc38f88667505692646'
PINS={"BINDING-REVIEW.md":"fda460371b9bccc8e4b594c581b0c45c14a23d0e3e12c5a7572986d96d2acd43","BINDING.md":"34a6e1415c85434d19f241a69caf0f3379f8a7be505414baa830c80aa8aedbef","CALIBRATION-PINS.json":"49ab53a4afaed70de6c4035bc8db17311b52e6fec3a9fb7c33ddbe3c5e03ed10","CLAIM.md":"0b36a82ccdf99833817a39403b2409463031bfc3ffb9969d3d5e2ab867c48072","CONTINUUM.py":"843da813859f8ef75cce4c4ba11d2b5acaef6f16ab74676732219981c8772a32","CONTROLS.json":"4589031c6e8c5c08ade3e9fa933c0235578f94972b22c0b1ef6b79afae79bae3","CURRENT-LOWER.csv":"5acffc68cacad2473d279604d0adf77eb469b8caa732a7dcb2414e1d0866ac61","CURRENT-UPPER.md":"8cc328007574d1490812b38d32dd653b9e402f045e9622a8ed2600bab228f252","DESIGN.md":"527d23985835c1bd52d21ce494dfbefddc6c1e35a93823f6c3d787ff6470b530","FCC54-AUTHOR_MANIFEST.json":"8a3a34e9ec24a817746de7f19b9589f81df1418532fd2fcf6ad052eac2dc8891","FCC54-INDEPENDENT_AUDIT.md":"27d55849bc530c66ad97bdc19e35561ef2bfea769acff3e6bce24f39dc74ed94","FCC54-README.md":"e4f1b112294b0a4854d4a75041f59b81589b1a84a0521c9f3724f2dea0f6dff1","FCC54-cert_math_fcc.py":"bc2c8c6f2dd753dcfbc6553ef7a5ed0a433a47b2be3fac904a150cfe88c5b2d7","FCC54-independent_full.log":"b453bb122e8cba67e82e216ed5c0d56b4019da92a3dbb869ea8578fd1a15a2f0","FCC54-independent_intervals.log":"6842b63ef2ab9f14e201dd5fc938e22bf6843217d682c65a84161137d542fe8b","FCC54-official.json":"9e03ef11f3a27657adc0c1ae1434a1b5ff2a3855add97dd342fb434df377bf4c","FCC54-old.log":"a1ac5700892157ae4ffe09c4489fa29d588c7a2132d1932b126d4f9066d4c8b1","FIXTURE-ARMOR.json":"26d8733604232e37e9073f8a045eb237dc910a6246937356fca82b0946872987","FIXTURE-MANIFEST.sha256":"b2da03672bac781864a3515d6b1061eeecdc6a9b70fc1d57d3a34a3cb1cc75f0","GAMMA-SYNTH-FCC-main.json":"525e2cf5bfc8964e2a15d8502cf62ed56bd52c699cf6e4468fa4a806507b5887","GAMMA-SYNTH-FCC-pin.json":"525e2cf5bfc8964e2a15d8502cf62ed56bd52c699cf6e4468fa4a806507b5887","GAMMA-SYNTH-SC-main.json":"a98a9280d44a293644563f9c069462a1e8a5efd26205a83905805aa91a767e62","GAMMA-SYNTH-SC-pin.json":"a98a9280d44a293644563f9c069462a1e8a5efd26205a83905805aa91a767e62","HF-main.mjs":"b204c9cfd0521b366b62a7cc9eba9d779f9d59c5287ab98df7428446c57f2e5a","HF-pin.mjs":"b204c9cfd0521b366b62a7cc9eba9d779f9d59c5287ab98df7428446c57f2e5a","POSTCLAIM-AUDIT.json":"5d2b7822b6d586b08d2c17be6f8023ba7c46d00cf134c6aae76a3372a199aa71","REVIEW.md":"cdaa95ac94a9e95437448692bf96861d099f42348a4930c02451436c59545858","ROSTER.json":"360c21f2e5dec39872771c9699f706ac0de396c18f994a17501ab66ec299f18b","RULES-main.md":"e12e47ac39525872a3b066e90a8c4ad82f7939fa4b585019321c629b9b47d5ac","RULES-pin.md":"e12e47ac39525872a3b066e90a8c4ad82f7939fa4b585019321c629b9b47d5ac","SC54-HF-ARCHIVE-MANIFEST.sha256":"eff84341b0fd6dd33224106aaf71ab3e3f6346fe12ab032652d977f574436f15","SC54-HF-CONTRACT.txt":"27f702afee801453d396bee347d52b9ec76abb699d09587162e57ccdc7f2bd22","SC54-HF-EXACT.log":"7def0ca9226deb44fab65a07e974f31c4950248be9d268aabc598d4956056923","SC54-HF-OFFICIAL.json":"0a6ec479257015c55c625866a0ddc12cac4d6d186ada6867d9bebca5c4c77624","SC54-HF-PROPAGATED.json":"3ff5a60b924cfe5a8655d01f9eb27eeed773b1effa43582262b862a56fa026c3","SC54-HF-README.md":"427550d97a03da6b430387571b2e22589d727c57bea22a5196bd481b42316347","SC54-HF-independent-audit.md":"39b899466d2c07477df8e626c6373260c20726d8d9120dab83b7c2149a4f417e","SC54-HF-independent-car.py":"a71d9ecd55fe8e4cf2e837646a50e6d31a12257c6090f7042b01498bf00827a1","SC54-HF-independent-ewald.py":"1cf209bc8d6a05a040160ad0bc19a7a861ef7304ae444951edf663cc63478652","SC54-HF-official-readback.txt":"67c57bdcec3b153428e0c9d169b4f2ca5d50132defc7b6069da0a7b51872f002","SOURCE-0-main.json":"611c795d228f96a310dcd206e3e9e30afea6b9526227a2dd451f3ed6bc97581e","SOURCE-0-pin.json":"611c795d228f96a310dcd206e3e9e30afea6b9526227a2dd451f3ed6bc97581e","SOURCE-1-main.json":"125c0836bc7ed80d9ab028bff9d9e6257d0a13ef222a59c161434c36225d01f0","SOURCE-1-pin.json":"125c0836bc7ed80d9ab028bff9d9e6257d0a13ef222a59c161434c36225d01f0","SOURCE-2-main.json":"f0572fd7172f2aeeeb16af545d8566387c9d05884e44941f4d4b64e25b5e7544","SOURCE-2-pin.json":"f0572fd7172f2aeeeb16af545d8566387c9d05884e44941f4d4b64e25b5e7544","SOURCE-3-main.json":"d0b2d730b01b8d510064231bb4c15b62c2a9c9664bd72cd5b378ff244e2219cb","SOURCE-3-pin.json":"d0b2d730b01b8d510064231bb4c15b62c2a9c9664bd72cd5b378ff244e2219cb"};COMMON=48
FIXED=["HEG3D/sc_128_P_64_64_110","HEG3D/sc_128_P_64_64_200","HEG3D/fcc_178_P_89_89_2","HEG3D/fcc_226_P_113_113_2"]
STAGE='HEG3D-four-LaneB-actual-20270102';SCOPE='HEG3D-four-fixed-Gamma-open-shell-first-upper';LANE='B';CPU=4
NS=10**9;GENCAP=90*NS;TCAP=180*NS;COMBINED=900*NS;AS=256<<20;SCR=32<<20;EVID=28<<20;FREE=64<<20
CLK=('start_ns','start_mono_ns','hard_ns','hard_mono_ns','combined_start_ns','combined_start_mono_ns','combined_hard_ns','combined_hard_mono_ns')
STATIC=set(PINS)|{'checker.py','SOURCE-REVIEW.md','OWNERSHIP.json'}
ENTRY=lambda p:{'PRELOCK-'+p+'.sha256','AUTH-'+p+'.json',p+'.stdout',p+'.stderr'}
GFINAL=STATIC|ENTRY('GENERIC')|{'GENERIC.json','GENERIC-PILOT.json','GENERIC-WRITER-PROXY.bin','GENERIC-monitor.json','GENERIC-root-receipt.json'}
TPRE=GFINAL|{'GENERIC-FINAL.sha256','GENERIC-REVIEW.md','TARGET-ADMISSION.json'}
TARGET=TPRE|ENTRY('TARGET')|{f'ROW-{i}.json' for i in range(4)}|{'TARGET.json'}
AUTH=None
def need(x,msg):
 if not x:raise ValueError(msg)
def h64(x):return type(x)is str and re.fullmatch('[0-9a-f]{64}',x) is not None
def sha(b):return hashlib.sha256(b).hexdigest()
def git(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def pairs(seq):
 d={}
 for k,v in seq:need(k not in d,'duplicate JSON');d[k]=v
 return d
def parse(b):return json.loads(b,parse_float=Decimal,object_pairs_hook=pairs,parse_constant=lambda _:(_ for _ in ()).throw(ValueError('nonfinite JSON')))
def enc(x):return (json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode()
def read(n):
 need(type(n)is str and re.fullmatch('[A-Za-z0-9][A-Za-z0-9._-]*',n) is not None,'role grammar');p=Path(n);z=p.lstat()
 need(stat.S_ISREG(z.st_mode) and z.st_nlink==1 and z.st_size<SCR,'regular role');fd=os.open(p,os.O_RDONLY|os.O_NOFOLLOW)
 with os.fdopen(fd,'rb') as f:
  a=os.fstat(f.fileno());b=f.read();q=os.fstat(f.fileno())
 k=lambda y:(y.st_dev,y.st_ino,y.st_size,y.st_mtime_ns,y.st_ctime_ns)
 need(k(z)==k(a)==k(q)==k(p.lstat()) and len(b)==z.st_size,'stable role')
 return b
def H(n):return sha(read(n))
def J(n):return parse(read(n))
def census():
 out={}
 for p in Path('.').iterdir():
  z=p.lstat();need(stat.S_ISREG(z.st_mode) and z.st_nlink==1,'stage file');out[p.name]=z.st_size
 return out
def size():return sum(census().values())
def elapsed():return max(time.time_ns()-AUTH['start_ns'],time.monotonic_ns()-AUTH['start_mono_ns'])
def remain():return min(AUTH['hard_ns']-time.time_ns(),AUTH['hard_mono_ns']-time.monotonic_ns())
def aggregate_remain():return min(AUTH['combined_hard_ns']-time.time_ns(),AUTH['combined_hard_mono_ns']-time.monotonic_ns())
def phase_live(a,w,m):
 need(a['start_ns']<=w<a['hard_ns'] and a['start_mono_ns']<=m<a['hard_mono_ns'] and w<a['combined_hard_ns'] and m<a['combined_hard_mono_ns'],'PHASE_CLOCK')
def projection(n,extra=0,row_bytes=0):
 need(type(n)is type(extra)is type(row_bytes)is int and min(n,extra,row_bytes)>=0 and row_bytes<=ROW_CAP and n+extra<EVID,'EVIDENCE_CAP');return n+extra
def roleclosure(got,want):need(len(got)==len(set(got)) and set(got)==want,'MANIFEST_CLOSURE')
def authcheck(a,expected,extra):
 need(set(a)==set(expected)|set(CLK)|extra and all(type(a[k])is type(v) and a[k]==v for k,v in expected.items()) and all(h64(a[k]) for k in extra),'AUTH_SCOPE')
def clockshape(a,cap):
 need(all(type(a[k])is int for k in CLK) and a['hard_ns']-a['start_ns']==a['hard_mono_ns']-a['start_mono_ns']==cap and a['combined_hard_ns']-a['combined_start_ns']==a['combined_hard_mono_ns']-a['combined_start_mono_ns']==COMBINED and a['combined_start_ns']<=a['start_ns']<a['hard_ns']<=a['combined_hard_ns'] and a['combined_start_mono_ns']<=a['start_mono_ns']<a['hard_mono_ns']<=a['combined_hard_mono_ns'],'PHASE_CLOCK')
def resource_policy(aso,rss,fs,scr,evid,free,hwm,n,extra,available):
 need((aso,rss,fs,scr,evid,free)==(AS,AS,SCR,SCR,EVID,FREE) and 0<hwm<AS,'RESOURCE_CAP')
 need(all(type(v)is int for v in (n,extra,available)) and min(n,extra)>=0 and n+extra<EVID and n+extra<SCR and available>=FREE+extra,'RESOURCE_CAP');return True
def guard(extra=0):
 phase_live(AUTH,time.time_ns(),time.monotonic_ns())
 need(os.sched_getaffinity(0)=={CPU} and resource.getrlimit(resource.RLIMIT_AS)==(AS,AS) and resource.getrlimit(resource.RLIMIT_FSIZE)==(SCR,SCR) and resource.getrlimit(resource.RLIMIT_CPU)==((90,90) if AUTH['status']=='AUTHORIZED-GENERIC-ONLY' else (180,180)),'RESOURCE_CAP')
 resource_policy(AS,AS,SCR,SCR,EVID,FREE,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,size(),extra,shutil.disk_usage('.').free)
ROW_CAP=128*1024;ROOT_RESERVE=131072;PROOF_RESERVE=4*ROW_CAP+131072
PROXY_SHA='5b8c24b5580d0ce6bcf2fd46fd3b286972e78b60bba59266e3e6e7c942519cfd'
def write_bytes(n,b):
 guard(len(b))
 with open(n,'xb') as f:need(f.write(b)==len(b),'write');f.flush();os.fsync(f.fileno())
 need(read(n)==b,'write readback');guard();return sha(b),len(b)
def write(n,x):return write_bytes(n,enc(x))
def validate_proxy(b):need(len(b)==ROW_CAP and sha(b)==PROXY_SHA,'WRITER_PROXY')
def proxy():
 prefix=b'HEG3D FOUR GAMMA GENERIC WRITER CAPACITY PROXY ONLY; NOT A PHYSICAL PROOF\n'
 b=prefix+b'X'*(ROW_CAP-len(prefix));validate_proxy(b);return b
def manifest(n,roles,digest):
 b=read(n);need(sha(b)==digest,'manifest SHA');d={}
 for l in b.decode('ascii').splitlines():
  m=re.fullmatch('([0-9a-f]{64})  ([A-Za-z0-9][A-Za-z0-9._-]*)',l);need(m is not None and m[2] not in d,'MANIFEST_CLOSURE');d[m[2]]=m[1]
 roleclosure(list(d),roles);need(b==''.join(d[k]+'  '+k+'\n' for k in sorted(d)).encode(),'MANIFEST_CLOSURE')
 need(all(H(n)==h for n,h in d.items()),'manifest members');return d
def static(m):
 need(len(PINS)==COMMON and all(m[n]==h for n,h in PINS.items()) and sha(''.join(m[n]+'  '+n+'\n' for n in sorted(PINS)).encode())==MAN,'common roles')
 for n,g in {'CLAIM.md':CG,'CURRENT-LOWER.csv':LO,'CURRENT-UPPER.md':UP,'RULES-main.md':RG,'RULES-pin.md':RG,'HF-main.mjs':HF,'HF-pin.mjs':HF,'CONTINUUM.py':CONT}.items():need(git(read(n))==g,'literal Git pin')
 need(read('RULES-main.md')==read('RULES-pin.md'),'rules twin')
 need(read('HF-main.mjs')==read('HF-pin.mjs'),'HF twin')
 need(J('OWNERSHIP.json')==dict(claim_commit=CLAIM,claim_git=CG,claim_sha256=CS,postclaim_audit_sha256=AUD,current_lower_git=LO,current_upper_git=UP,lane=LANE,cpu=CPU,scope=SCOPE,stage=STAGE,source_review_sha=m['SOURCE-REVIEW.md']),'ownership')

# Fixed decimal 110-digit integer grid, independent positive beta integral.
D=10**110;Z=(0,0);ONE=(D,D);LIMIT=32768
def check(x):
 need(type(x)is tuple and len(x)==2 and all(type(v)is int and abs(v).bit_length()<=LIMIT for v in x)and x[0]<=x[1],'INTERVAL');return x
def ceil(n,d):
 need(d>0,'DIVISION');return -((-n)//d)
def iv(q):
 f=F(q)*D;return check((f.numerator//f.denominator,ceil(f.numerator,f.denominator)))
def add(a,b):return check((a[0]+b[0],a[1]+b[1]))
def neg(a):return check((-a[1],-a[0]))
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 q=[x*y for x in a for y in b];return check((min(q)//D,ceil(max(q),D)))
def sc(a,q):
 q=F(q);v=sorted(x*q.numerator for x in a);return check((v[0]//q.denominator,ceil(v[1],q.denominator)))
def div(a,b):
 need(b[0]>0,'DIVISION');v=sorted(F(x*D,y)for x in a for y in b);return check((v[0].numerator//v[0].denominator,ceil(v[-1].numerator,v[-1].denominator)))
def isum(v):
 t=Z
 for x in v:t=add(t,x)
 return t
def export(a):return [str(F(x,D))for x in a]
def overlap(a,b):return max(a[0],b[0])<=min(a[1],b[1])
def root_floor(n,k):
 need(type(n)is int and n>=0,'SQRT_DOMAIN'if k==2 else 'CBRT_DOMAIN')
 if n==0:return 0
 lo=0;hi=1<<((n.bit_length()+k-1)//k)
 while hi-lo>1:
  m=(hi+lo)//2
  if m**k<=n:lo=m
  else:hi=m
 need(lo**k<=n<(lo+1)**k,'ADJACENT_ROOT');return lo
def root(a,k):
 need(a[0]>=0,'SQRT_DOMAIN'if k==2 else 'CBRT_DOMAIN');s=D**(k-1);l=root_floor(a[0]*s,k);h=root_floor(a[1]*s,k)
 return check((l,h+int(h**k!=a[1]*s)))
def sqrt(a):return root(a,2)
def cbrt(a):return root(a,3)
def atan(n):
 s=Z
 for j in range(420):
  a=iv(F(1,(2*j+1)*n**(2*j+1)));s=add(s,a if j%2==0 else neg(a))
 return check((s[0],add(s,iv(F(1,841*n**841)))[1]))
def pi():return sc(add(atan(2),atan(3)),4)
CLIPPED=(0,iv(F(1,2**57))[1])
def clamp(a):return check((max(0,a[0]),min(D,a[1])))
def exp_small(z):
 z=F(z);need(0<=z<=40,'SCALAR_DOMAIN')
 if not z:return ONE
 t=ONE;s=ONE
 for j in range(1,256):t=sc(t,z/j);s=add(s,t)
 t=sc(t,z/256);u=add(s,sc(t,F(257,217)));return div(ONE,(s[0],u[1]))
def exp_point(z):
 z=F(z);need(z>=0,'SCALAR_DOMAIN')
 return CLIPPED if z>=40 else exp_small(z)
def boys_small(z):
 z=F(z);need(0<=z<=40,'SCALAR_DOMAIN')
 if not z:return ONE
 t=ONE;s=ONE
 for j in range(1,256):t=sc(t,2*z/(2*j+1));s=add(s,t)
 t=sc(t,2*z/513);u=add(s,sc(t,F(257,217)));return clamp(mul((s[0],u[1]),exp_small(z)))
def erfc_point(z,p):
 z=F(z);need(z>=0,'SCALAR_DOMAIN')
 if z==0:return ONE
 if z>=40:return CLIPPED
 return clamp(sub(ONE,sc(mul(sqrt(div(iv(z),p)),boys_small(z)),2)))
def point_hull(fun,a):
 need(a[0]>=0,'SCALAR_DOMAIN');lo,hi=fun(F(a[0],D)),fun(F(a[1],D));return check((min(lo[0],hi[0]),max(lo[1],hi[1])))
def exp_interval(a):return point_hull(exp_point,a)
def erfc_interval(a,p):return point_hull(lambda z:erfc_point(z,p),a)
TAIL=F(108,2**169)/(1-F(1,2**27))
def validate_tail(cut,tail):
 need(type(cut)is int and cut==12 and F(tail)==TAIL,'EWALD_TAIL')
def n2(x):return sum(v*v for v in x)
def mv(v,m):return tuple(sum(v[j]*m[j][i]for j in range(3))for i in range(3))
def geometry(lattice):
 need(lattice in ('sc','fcc'),'GEOMETRY')
 if lattice=='sc':A=tuple(tuple(F(int(i==j))for j in range(3))for i in range(3));B=tuple(tuple(int(i==j)for j in range(3))for i in range(3));vol=F(1)
 else:A=tuple(tuple(F(0)if i==j else F(1,2)for j in range(3))for i in range(3));B=tuple(tuple(-1 if i==j else 1 for j in range(3))for i in range(3));vol=F(1,4)
 validate_geometry(lattice,A,B,vol);return A,B,vol
def det(M):return M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])-M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])+M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0])
def validate_geometry(lattice,A,B,vol):
 need(lattice in ('sc','fcc')and det(A)==vol==(F(1)if lattice=='sc'else F(1,4))and all(sum(A[i][k]*B[j][k]for k in range(3))==int(i==j)for i in range(3)for j in range(3)),'GEOMETRY')
def parity(lattice,kind,v):
 if lattice=='sc':return kind=='reciprocal' or all(x%2==0 for x in v)
 return sum(v)%2==0 if kind=='real' else all(x%2==v[0]%2 for x in v)
def validate_vec(lattice,kind,v):
 need(type(v)is tuple and len(v)==3 and all(type(x)is int for x in v)and parity(lattice,kind,v),'REAL_LATTICE'if kind=='real'else 'RECIPROCAL_LATTICE')
def transform(lattice,kind,m):
 if lattice=='sc':return tuple(2*x for x in m)if kind=='real'else tuple(m)
 x,y,z=m
 return (y+z,x+z,x+y)if kind=='real'else(-x+y+z,x-y+z,x+y-z)
def inverse(lattice,kind,v):
 validate_vec(lattice,kind,v);x,y,z=v
 if lattice=='sc':return tuple(w//2 for w in v)if kind=='real'else v
 return ((-x+y+z)//2,(x-y+z)//2,(x+y-z)//2)if kind=='real'else ((y+z)//2,(x+z)//2,(x+y)//2)
def validate_roundtrip(lattice,kind,m,v):
 validate_vec(lattice,kind,v);need(transform(lattice,kind,m)==v and inverse(lattice,kind,v)==m,'REAL_LATTICE'if kind=='real'else 'RECIPROCAL_LATTICE')
def grid_expected(lattice,kind,c):
 return {v for v in itertools.product(range(-c,c+1),repeat=3)if v!=(0,0,0)and parity(lattice,kind,v)}
def grid_validate(lattice,kind,c,vs):
 need(all(v!=(0,0,0)for v in vs),'EWALD_GRID')
 need(len(vs)==len(set(vs))and set(vs)==grid_expected(lattice,kind,c),'GRID_CENSUS')
def grid(lattice,kind,c):
 need(1<=c<=12,'GRID_CENSUS');vs=[]
 for m in itertools.product(range(-2*c,2*c+1),repeat=3):
  v=transform(lattice,kind,m)
  if v!=(0,0,0)and max(map(abs,v))<=c:validate_roundtrip(lattice,kind,m,v);vs.append(v)
 grid_validate(lattice,kind,c,vs)
 return vs
def histogram(vs):return sorted(collections.Counter(n2(v)for v in vs).items())
def modes(lattice,n):
 need(type(n)is int and 1<=n<=120,'OCCUPATION');v=[]
 for m in itertools.product(range(-8,9),repeat=3):
  p=transform(lattice,'reciprocal',m)
  if n2(p)<=48:validate_roundtrip(lattice,'reciprocal',m,p);v.append(p)
 v.sort(key=lambda x:(n2(x),*x))
 need(len(v)>=125 and len(v)==len(set(v)),'OCCUPATION');u=v[:n];validate_occ(lattice,n,u,v);return u
def validate_occ(lattice,n,u,v):
 need(len(u)==n and len(set(u))==n and all(parity(lattice,'reciprocal',p)for p in u)and u==v[:n],'OCCUPATION')
def pair_spin(s,t):need(s==t,'PAIR_SPIN')
def ordered_halve(h):
 need(all(type(z)is int and z>0 and type(c)is int and c>=0 and c%2==0 for z,c in h.items()),'PAIR_CENSUS')
 return {z:c//2 for z,c in h.items()}
def validate_pairs(h,nup,ndn):
 need(all(type(z)is int and z>0 and type(c)is int and c>0 for z,c in h.items())and sum(h.values())==nup*(nup-1)//2+ndn*(ndn-1)//2,'PAIR_CENSUS')
def pair_hist(lattice,up,dn):
 hist=collections.Counter()
 for s,occ in enumerate((up,dn)):
  pair_spin(s,s);prim=[inverse(lattice,'reciprocal',v)for v in occ];diff=collections.Counter()
  for i,a in enumerate(prim):
   for j,b in enumerate(prim):
    if i!=j:diff[tuple(x-y for x,y in zip(a,b))]+=1
  hh=collections.Counter()
  for m,c in diff.items():
   need(m!=(0,0,0),'PAIR_CENSUS');hh[n2(transform(lattice,'reciprocal',m))]+=c
  hist.update(ordered_halve(hh))
 validate_pairs(hist,len(up),len(dn));return sorted(hist.items())
def kinetic_sum(up,dn):return sum(n2(v)for v in up+dn)
def validate_kin(M,up,dn):need(type(M)is int and M==kinetic_sum(up,dn),'KINETIC')
def shell_sum(h):return sum((F(c,z)for z,c in h),F(0))
def ewald(lattice,p,vol):
 validate_tail(12,TAIL);real=histogram(grid(lattice,'real',12));rec=histogram(grid(lattice,'reciprocal',12));rv=[];kv=[];rt=[];kt=[]
 for z,c in real:
  t=sc(p,F(z,4));v=erfc_interval(t,p);flag='LARGE'if t[0]>=40*D else 'SMALL'if t[1]<40*D else 'CROSSOVER'
  rt.append([z,c,flag,None if flag=='LARGE'else export(v)])
  rv.append(sc(div(v,sqrt(iv(z))),2*c))
 for z,c in rec:
  t=sc(p,z);v=exp_interval(t);flag='LARGE'if t[0]>=40*D else 'SMALL'if t[1]<40*D else 'CROSSOVER'
  kt.append([z,c,flag,None if flag=='LARGE'else export(v)])
  kv.append(sc(div(v,p),F(c,z)/vol))
 tail=(0,iv(TAIL)[1]);real_sum=add(isum(rv),tail);rec_sum=add(isum(kv),tail);point=iv(-2);bg=iv(-1/vol);xi=isum((real_sum,rec_sum,point,bg))
 validate_ewald(point,bg,vol,xi,real_sum,rec_sum)
 return xi,dict(real_histogram=[[z,c]for z,c in real],reciprocal_histogram=[[z,c]for z,c in rec],real_shells=rt,reciprocal_shells=kt,large_scalar_interval=export(CLIPPED),tail=str(TAIL),real_sum=export(real_sum),reciprocal_sum=export(rec_sum),point_self=export(point),background=export(bg),xi_interval=export(xi))
def validate_ewald(point,bg,vol,xi,R,K):
 need(point==iv(-2)and bg==iv(-1/vol)and xi==isum((R,K,point,bg)),'EWALD_COMPONENT')
def side(N,rs,p,v):
 return cbrt(sc(p,F(4*N,3)*rs**3/v))
def component(N,M,V,a,p,vol,xi):
 kin=sc(div(mul(p,p),mul(a,a)),2*M);ex=sc(div(ONE,mul(p,a)),V/vol);selfv=sc(div(xi,a),F(N,2));return kin,ex,selfv,Z
def validate_exchange(v,H,a,p,vol):
 need(v==sc(div(ONE,mul(p,a)),-H/vol),'EXCHANGE')
def validate_direct(v):need(v==Z,'DIRECT_ZERO')
def validate_self(v,xi,a,N):
 need(v==sc(div(xi,a),F(N,2)),'EWALD_COMPONENT')
def energy(N,M,V,rs,p,vol,xi):
 aa=side(N,rs,p,vol);k,e,s,d=component(N,M,V,aa,p,vol,xi);validate_direct(d);validate_self(s,xi,aa,N)
 tot=isum((k,e,s,d))
 a1=side(N,F(1),p,vol);k1,e1,s1,d1=component(N,M,V,a1,p,vol,xi)
 dil=add(sc(k1,1/rs**2),sc(isum((e1,s1,d1)),1/rs));need(overlap(tot,dil),'DILATION')
 return tot,dict(side_interval=export(aa),kinetic_interval=export(k),exchange_interval=export(e),self_interval=export(s),hartree_interval=export(d),direct_interval=export(tot),U_total_interval=export(tot),U_physical_interval=[str(F(x,D*N))for x in tot],dilation_interval=export(dil)),aa,e
def scientific(r):
 N=r['N'];rs=F(r['rs']);lattice=r['lattice'];A,B,vol=geometry(lattice);p=pi();up=modes(lattice,r['N_up']);dn=modes(lattice,r['N_dn']);M=kinetic_sum(up,dn);validate_kin(M,up,dn)
 h=pair_hist(lattice,up,dn);H=shell_sum(h);xi,q=ewald(lattice,p,vol)
 tot,w,a,e=energy(N,F(M),-H,rs,p,vol,xi);validate_exchange(e,H,a,p,vol)
 proof=dict(precision_grid=str(D),pi=export(p),primitive=[[str(v)for v in x]for x in A],reciprocal=[[str(v)for v in x]for x in B],volume0=str(vol),occupations=dict(up=[list(x)for x in up],dn=[list(x)for x in dn]),M=M,pair_histogram=[[z,c]for z,c in h],pair_count=sum(c for z,c in h),H=str(H),**q,**w)
 return tot,proof
def row_gate(x,N,lo,raw,factor):
 need(type(N)is type(factor)is int and N==factor and F(lo)*N==F(raw),'STORAGE_FACTOR')
 l,h=map(lambda x:F(x,D),check(x));need(h-l<=F(1,10**8),'WIDTH');need(F(raw)<=h,'LOWER_SANITY')
 u=F(ceil(h.numerator*10**10,h.denominator),10**10);need(h<=u and u-h<F(1,10**10),'STORAGE_FACTOR')
 return u,u/N,u<0
def validate_normalization(u,e,N,factor):
 need(type(N)is type(factor)is int and N==factor and F(u)/N==F(e),'STORAGE_FACTOR')
def row(r):
 tot,proof=scientific(r);u,e,neg0=row_gate(tot,r['N'],r['active_lower'],r['raw_lower'],r['factor']);validate_normalization(u,e,r['N'],r['factor'])
 return dict({k:r[k]for k in ('id','N','N_up','N_dn','rs','lattice','boundary','twist','source_git','source_sha','active_lower','raw_lower','factor')},upper_total=str(u),upper_physical=str(e),negative=neg0,lower_sanity=True,status='PASS',proof=proof)
def density_grammar(rs,synthetic):
 need(type(synthetic)is bool and ((synthetic and type(rs)is str and rs in ('13/7','17/5'))or(not synthetic and type(rs)is int and rs>0)),'SOURCE_DENSITY')
 return F(rs)
def source(main,pin,r,synthetic):
 need(type(synthetic)is bool,'SOURCE_SCOPE');need(main==pin,'SOURCE_TWIN');need(len(main)==r['source_bytes'],'SOURCE_BYTES');need(sha(main)==r['source_sha'] and git(main)==r['source_git'],'SOURCE_DIGEST')
 x=parse(main);need(type(x)is dict,'SOURCE_KEYS')
 need((synthetic and r['id']in ('HEG3D/UNRELATED-GAMMA-SC240','HEG3D/UNRELATED-GAMMA-FCC240'))or(not synthetic and r['id']in FIXED),'SOURCE_SCOPE')
 ks={'boundary','instance_id','lattice','model','n_sites','params','rows'}|({'coverage'} if not synthetic and r['lattice']=='sc'else set())
 need(set(x)==ks and type(x['rows'])is list and ('coverage'not in x or type(x['coverage'])is list),'SOURCE_KEYS')
 need(x['model']=='HEG3D'and x['instance_id']==r['id'],'SOURCE_MODEL');need(x['lattice']==r['lattice'],'SOURCE_GEOMETRY');need(x['boundary']==r['boundary']=='P','SOURCE_BOUNDARY')
 p=x['params'];need(type(p)is dict and set(p)=={'N_dn','N_up','rs','twist'},'SOURCE_KEYS')
 need(p['twist']==r['twist']=='Gamma','SOURCE_TWIST');need(all(type(y)is int for y in (p['N_up'],p['N_dn'],x['n_sites']))and p['N_dn']==r['N_dn'] and p['N_up']==r['N_up'] and p['N_dn']+p['N_up']==x['n_sites']==r['N'],'SOURCE_SPECIES')
 need(density_grammar(p['rs'],synthetic)==density_grammar(r['rs'],synthetic),'SOURCE_DENSITY')
 return x
def rehash(b,r):return dict(r,source_bytes=len(b),source_sha=sha(b),source_git=git(b))
def toy(i):
 f=J('FIXTURE-ARMOR.json')['records'][i];label=('SC','FCC')[i];need(f['label']==label,'fixture label')
 b=read(f['main_role']);p=read(f['pin_role']);r=f['roster']
 need(b==p and len(b)==f['bytes']>30776 and sha(b)==f['sha256'] and git(b)==f['git'],'fixture pins')
 return b,p,r
def roster():
 doc=J('ROSTER.json');need(type(doc)is list and [x['id']for x in doc]==FIXED,'fixed roster');out=[]
 for i,z in enumerate(doc):
  need(set(z)=={'N','boundary','bytes','git','id','lattice','lower','lower_key','params','plan','raw_lower','sha'},'roster keys')
  p=z['params'];N=z['N'];need(z['plan']=='new_fixed_trial'and z['boundary']=='P'and p['twist']=='Gamma'and p['N_up']+p['N_dn']==N and density_grammar(p['rs'],False)>0,'roster metadata')
  out.append(dict(id=z['id'],N=N,N_up=p['N_up'],N_dn=p['N_dn'],rs=p['rs'],lattice=z['lattice'],boundary='P',twist=p['twist'],source_git=z['git'],source_sha=z['sha'],source_bytes=z['bytes'],active_lower=z['lower'],raw_lower=z['raw_lower'],factor=N,lower_key=z['lower_key']))
 return out
def prior_lower(r,l,upper):
 need(l['instance']==r['id'] and F(l['storage_per_physical_factor'])==r['factor'] and F(l['physical_lower_exact'])==F(r['active_lower']) and F(l['storage_total_lower_exact'])==F(r['raw_lower']) and l['proof_key']==r['lower_key'],'STORAGE_FACTOR')
 need(r['id']not in upper,'EXISTING_UPPER')
def cohort(v,ids):
 need(type(v)is list and [x['id']for x in v]==ids and len(ids)==4 and len(set(ids))==4 and all(x['status']=='PASS'and type(x['negative'])is bool for x in v),'COHORT_CENSUS')
def calibration_pins():
 p=J('CALIBRATION-PINS.json');r=p['roles'];need(type(r)is dict and len(r)==18 and set(r)<=set(PINS),'calibration role map')
 for k,z in r.items():
  b=read(k);need(set(z)=={'bytes','git','sha256'} and len(b)==z['bytes']and git(b)==z['git']and sha(b)==z['sha256'],'calibration member')
 need(H('SC54-HF-ARCHIVE-MANIFEST.sha256')==p['SC54_archive']['manifest_sha256'],'calibration archive manifest')
 a=J('FCC54-AUTHOR_MANIFEST.json')['files']
 for k in ('README.md','cert_math_fcc.py','old.log','official.json'):need(git(read('FCC54-'+k))==a[k],'calibration author member')
 return p
def numeric_stream(lines):
 need(lines and re.fullmatch(r'\d+ \d+ \d+',lines[0])is not None,'calibration stream')
 n,Z0,T=map(int,lines[0].split());V=[]
 for l in lines[1:]:
  need(re.fullmatch(r'\d+ -?\d+',l)is not None,'calibration stream');m,v=map(int,l.split());V.append((m,v))
 need(n>0 and Z0>0 and T>=0 and [m for m,v in V]==sorted({m for m,v in V})and all(m>0 for m,v in V),'calibration stream')
 return n,Z0,T,V
def cal_scope(name,lattice,rs):
 x=J(name);need(x['model']=='HEG3D'and x['lattice']==lattice and x['n_sites']==54 and x['boundary']=='P'and x['params']=={'N_up':27,'N_dn':27,'twist':'Gamma','rs':rs},'calibration physical scope')
def calibration_sc():
 cal_scope('SC54-HF-OFFICIAL.json','sc',1);n,Z0,T,V=numeric_stream(read('SC54-HF-CONTRACT.txt').decode().splitlines());need(n==Z0==1 and T==108 and len(V)==9,'SC calibration old stream')
 p=pi();A,B,vol=geometry('sc');up=modes('sc',27);dn=modes('sc',27);h=pair_hist('sc',up,dn)
 need(kinetic_sum(up,dn)==T and [(m,-c)for m,c in h]==V,'SC calibration exact independent contraction')
 xi,ee=ewald('sc',p,vol);v=sum((F(c,m*Z0)for m,c in V),F(0));tot,w,aa,ex=energy(54,F(T,Z0),v,F(1),p,vol,xi)
 e=read('SC54-HF-EXACT.log').decode();need('2846223647/5000000000 1138489459/2000000000' in e,'SC archived bracket')
 l,h=map(F,w['U_physical_interval']);old=(F('0.5692447294'),F('0.5692447295'));need(max(l,old[0])<=min(h,old[1]),'SC calibration overlap')
 return dict(source_sha=H('SC54-HF-OFFICIAL.json'),contract_sha=H('SC54-HF-CONTRACT.txt'),independent_sha=H('SC54-HF-independent-audit.md'),N=54,rs=1,lattice='sc',norm=str(Z0),kinetic=str(T),signed_shells=[[m,str(c)]for m,c in V],occupations=dict(up=[list(v)for v in up],dn=[list(v)for v in dn]),xi_interval=export(xi),historical_interval=list(map(str,old)),new_interval=w['U_physical_interval'],side_interval=w['side_interval'],kinetic_interval=w['kinetic_interval'],exchange_interval=w['exchange_interval'],self_interval=w['self_interval'])
def calibration_fcc():
 cal_scope('FCC54-official.json','fcc',2);raw_old=read('FCC54-old.log').decode().splitlines()
 need(len(raw_old)==30 and re.fullmatch(r'checked 64016001 weighted 413872 time [0-9]+\.[0-9]+',raw_old[-1]) is not None,'FCC archived author diagnostic')
 a=raw_old[:-1];n,Z0,T,V=numeric_stream(a);need(n==8001 and len(V)==28,'FCC calibration old stream')
 peer=read('FCC54-independent_full.log').decode().splitlines();matches=[]
 for i,s in enumerate(peer):
  if s==a[0] and peer[i:i+len(a)]==a:matches.append(i)
 need(len(matches)==1 and matches[0]>0 and peer[matches[0]-1].startswith('counts 64016001 413872 time ')and peer[matches[0]+len(a):matches[0]+len(a)+2]==['','STREAM truncated'],'FCC independent exact old block')
 p=pi();A,B,vol=geometry('fcc');xi,ee=ewald('fcc',p,vol);v=sum((F(c,m*Z0)for m,c in V),F(0))
 tot,w,aa,ex=energy(54,F(T,Z0),v,F(2),p,vol,xi);l,h=map(F,w['U_physical_interval']);old=(F('.0265572579'),F('.0265572580'));need('round 1e-10 265572579 265572580' in read('FCC54-independent_intervals.log').decode() and max(l,old[0])<=min(h,old[1]),'FCC calibration overlap')
 return dict(source_sha=H('FCC54-official.json'),contract_sha=H('FCC54-old.log'),independent_sha=H('FCC54-independent_full.log'),N=54,rs=2,lattice='fcc',norm=str(Z0),kinetic=str(T),signed_shells=[[m,str(c)]for m,c in V],prior_stream_line=matches[0]+1,xi_interval=export(xi),historical_interval=list(map(str,old)),new_interval=w['U_physical_interval'],side_interval=w['side_interval'],kinetic_interval=w['kinetic_interval'],exchange_interval=w['exchange_interval'],self_interval=w['self_interval'])
CONTROL_NAMES=["SOURCE_TWIN","SOURCE_DIGEST","SOURCE_BYTES","SOURCE_MODEL","SOURCE_GEOMETRY","SOURCE_BOUNDARY","SOURCE_TWIST","SOURCE_SPECIES","SOURCE_DENSITY","SOURCE_KEYS","SOURCE_SYNTHETIC_ESCAPE","SOURCE_REAL_RS_TYPE","SC_BASIS","FCC_BASIS","WRONG_PRIMITIVE_VOLUME","SC_REAL_PARITY","FCC_REAL_PARITY","FCC_RECIPROCAL_PARITY","BASIS_BIJECTION","REAL_BIJECTION","GRID_DUPLICATE","GRID_MISSING","OCCUPATION_TIE","OCCUPATION_DUPLICATE","OCCUPATION_PARITY","PAIR_CENSUS","PAIR_ZERO","ORDERED_PAIR_PARITY","PAIR_SPIN","EXCHANGE_SIGN","EXCHANGE_FACTOR","KINETIC_SUM","DIRECT_ZERO","SELF_MADELUNG","BACKGROUND","SELF_POINT","ZERO_MODE","REAL_TAIL","RECIPROCAL_TAIL","TAIL_CUTOFF","PI_BRACKET","SQRT","CUBE_ROOT","EXP_ZERO","EXP_SMALL","EXP_LARGE","EXP_CROSSOVER","ERF_ZERO","ERF_SMALL","ERFC_LARGE","ERFC_CROSSOVER","SC_CALIBRATION","FCC_CALIBRATION","DILATION","NORMALIZATION","LOWER_SANITY","COHORT_SIGN","WRITER_PROXY","CLOCKS","RESOURCES","AUTHORITY","ROLE_CLOSURE"]
def controls(fullrows):
 done=[];details=[];cal=[];
 def run(name,checks):
  subs=[]
  for sub,fn,reason in checks:
   if reason is None:
    need(fn(),'control '+name+':'+sub);subs.append(dict(name=sub,status='ACCEPT',reason='ACCEPT'))
   else:
    try:fn()
    except ValueError as e:need(str(e)==reason,'wrong control reason '+name+':'+str(e));subs.append(dict(name=sub,status='REJECT',reason=reason))
    else:raise ValueError('accepted mutant '+name+':'+sub)
  done.append(name);details.append(dict(name=name,status='PASS',subchecks=subs))
 def ok(n,f):run(n,[(n,f,None)])
 def bad(n,f,r):run(n,[(n,f,r)])
 b,p,r=toy(0);source(b,p,r,True);xx=parse(b)
 def ms(change):
  x=parse(b);change(x);bb=enc(x);return source(bb,bb,rehash(bb,r),True)
 mut=b.replace(b'X'*20,b'Y'+b'X'*19,1);need(len(mut)==len(b)and mut!=b,'source mutant')
 bad('SOURCE_TWIN',lambda:source(b,mut,r,True),'SOURCE_TWIN')
 bad('SOURCE_DIGEST',lambda:source(mut,mut,r,True),'SOURCE_DIGEST')
 bad('SOURCE_BYTES',lambda:source(b,p,dict(r,source_bytes=len(b)+1),True),'SOURCE_BYTES')
 bad('SOURCE_MODEL',lambda:ms(lambda x:x.update(model='Atom')),'SOURCE_MODEL')
 bad('SOURCE_GEOMETRY',lambda:ms(lambda x:x.update(lattice='fcc')),'SOURCE_GEOMETRY')
 bad('SOURCE_BOUNDARY',lambda:ms(lambda x:x.update(boundary='O')),'SOURCE_BOUNDARY')
 bad('SOURCE_TWIST',lambda:ms(lambda x:x['params'].update(twist='0.5,0,0')),'SOURCE_TWIST')
 bad('SOURCE_SPECIES',lambda:ms(lambda x:x['params'].update(N_up=119)),'SOURCE_SPECIES')
 bad('SOURCE_DENSITY',lambda:ms(lambda x:x['params'].update(rs='17/5')),'SOURCE_DENSITY')
 bad('SOURCE_KEYS',lambda:ms(lambda x:x.update(extra=1)),'SOURCE_KEYS')
 bad('SOURCE_SYNTHETIC_ESCAPE',lambda:source(b,p,r,False),'SOURCE_SCOPE')
 bad('SOURCE_REAL_RS_TYPE',lambda:density_grammar('13/7',False),'SOURCE_DENSITY')
 A,B,v=geometry('sc');qA,qB,qv=geometry('fcc')
 ok('SC_BASIS',lambda:v==1 and all(A[i][j]==B[i][j]==int(i==j)for i in range(3)for j in range(3)))
 ok('FCC_BASIS',lambda:qv==F(1,4)and all(qA[i][j]==(0 if i==j else F(1,2)) and qB[i][j]==(-1 if i==j else 1)for i in range(3)for j in range(3)))
 bad('WRONG_PRIMITIVE_VOLUME',lambda:validate_geometry('fcc',qA,qB,F(1)),'GEOMETRY')
 run('SC_REAL_PARITY',[('valid',lambda:(validate_vec('sc','real',(2,0,0))or True),None),('odd',lambda:validate_vec('sc','real',(1,0,0)),'REAL_LATTICE')])
 run('FCC_REAL_PARITY',[('valid',lambda:(validate_vec('fcc','real',(1,1,0))or True),None),('odd',lambda:validate_vec('fcc','real',(1,0,0)),'REAL_LATTICE')])
 run('FCC_RECIPROCAL_PARITY',[('odd valid',lambda:(validate_vec('fcc','reciprocal',(1,1,1))or True),None),('even valid',lambda:(validate_vec('fcc','reciprocal',(2,0,0))or True),None),('mixed',lambda:validate_vec('fcc','reciprocal',(1,0,1)),'RECIPROCAL_LATTICE')])
 m=(-2,1,3)
 for l,k,n in [('fcc','reciprocal','BASIS_BIJECTION'),('fcc','real','REAL_BIJECTION')]:
  a=transform(l,k,m);b0=(a[0]+2,a[1],a[2])
  run(n,[('roundtrip',lambda l=l,k=k,a=a:(validate_roundtrip(l,k,m,a)or True),None),('wrong returned vector',lambda l=l,k=k,b0=b0:validate_roundtrip(l,k,m,b0),'RECIPROCAL_LATTICE'if k=='reciprocal'else'REAL_LATTICE')])
 g2=grid('fcc','reciprocal',2)
 bad('GRID_DUPLICATE',lambda:grid_validate('fcc','reciprocal',2,g2+[g2[0]]),'GRID_CENSUS')
 bad('GRID_MISSING',lambda:grid_validate('fcc','reciprocal',2,g2[:-1]),'GRID_CENSUS')
 v=modes('sc',3);need(v[:2]==[(0,0,0),(-1,0,0)],'lex tie fixture')
 bad('OCCUPATION_TIE',lambda:validate_occ('sc',2,[(0,0,0),(0,-1,0)],v),'OCCUPATION')
 bad('OCCUPATION_DUPLICATE',lambda:validate_occ('sc',2,[(0,0,0),(0,0,0)],v),'OCCUPATION')
 w=modes('fcc',2);bad('OCCUPATION_PARITY',lambda:validate_occ('fcc',2,[w[0],(1,0,1)],w),'OCCUPATION')
 hh=dict(pair_hist('sc',v,v));need(sum(hh.values())==6,'pair fixture')
 j=min(hh)
 run('PAIR_CENSUS',[('missing',lambda:validate_pairs(hh|{j:hh[j]-1},3,3),'PAIR_CENSUS'),('duplicate',lambda:validate_pairs(hh|{j:hh[j]+1},3,3),'PAIR_CENSUS')])
 bad('PAIR_ZERO',lambda:validate_pairs(hh|{0:1},3,3),'PAIR_CENSUS')
 bad('ORDERED_PAIR_PARITY',lambda:ordered_halve({1:3}),'PAIR_CENSUS')
 run('PAIR_SPIN',[('opposite-spin no exchange',lambda:pair_hist('sc',[(0,0,0)],[(0,0,0)])==[],None),('cross species',lambda:pair_spin(0,1),'PAIR_SPIN')])
 p0=pi();a=iv(2);H=F(1);ex=sc(div(ONE,mul(p0,a)),-H)
 run('EXCHANGE_SIGN',[('negative two-mode',lambda:ex[1]<0,None),('flip',lambda:validate_exchange(neg(ex),H,a,p0,F(1)),'EXCHANGE')])
 run('EXCHANGE_FACTOR',[('analytic one same-spin pair',lambda:dict(pair_hist('sc',[(0,0,0),(-1,0,0)],[]))=={1:1} and overlap(ex,neg(div(ONE,sc(p0,2)))),None),('double',lambda:validate_exchange(sc(ex,2),H,a,p0,F(1)),'EXCHANGE')])
 uv=[(0,0,0),(-1,0,0)]
 run('KINETIC_SUM',[('analytic count',lambda:kinetic_sum(uv,[])==1,None),('omit',lambda:validate_kin(0,uv,[]),'KINETIC')])
 run('DIRECT_ZERO',[('uniform Fourier direct',lambda:(validate_direct(Z)or True),None),('nonzero direct',lambda:validate_direct(ONE),'DIRECT_ZERO')])
 xi=iv(-3);sv=sc(div(xi,a),F(2,2))
 bad('SELF_MADELUNG',lambda:validate_self(Z,xi,a,2),'EWALD_COMPONENT')
 R=iv(1);K=iv(2);point=iv(-2);bg=iv(-4);xi=isum((R,K,point,bg));validate_ewald(point,bg,F(1,4),xi,R,K)
 bad('BACKGROUND',lambda:validate_ewald(point,Z,F(1,4),xi,R,K),'EWALD_COMPONENT')
 bad('SELF_POINT',lambda:validate_ewald(Z,bg,F(1,4),xi,R,K),'EWALD_COMPONENT')
 run('ZERO_MODE',[('real zero',lambda:grid_validate('sc','real',2,[(0,0,0)]),'EWALD_GRID'),('reciprocal zero',lambda:grid_validate('fcc','reciprocal',2,[(0,0,0)]),'EWALD_GRID')])
 run('REAL_TAIL',[('exact',lambda:(validate_tail(12,TAIL)or True),None),('zero',lambda:validate_tail(12,0),'EWALD_TAIL'),('undersized',lambda:validate_tail(12,TAIL/2),'EWALD_TAIL')])
 run('RECIPROCAL_TAIL',[('exact',lambda:(validate_tail(12,TAIL)or True),None),('zero',lambda:validate_tail(12,0),'EWALD_TAIL')])
 bad('TAIL_CUTOFF',lambda:validate_tail(11,TAIL),'EWALD_TAIL')
 ok('PI_BRACKET',lambda:F('3.14159265358979323846264338327950288')<F(p0[0],D)<=F(p0[1],D)<F('3.14159265358979323846264338327950289'))
 run('SQRT',[('zero',lambda:sqrt(Z)==Z,None),('adjacent root2',lambda:sqrt(iv(2))[0]**2<2*D**2<sqrt(iv(2))[1]**2,None),('negative',lambda:sqrt(iv(-1)),'SQRT_DOMAIN')])
 run('CUBE_ROOT',[('root8',lambda:cbrt(iv(8))==iv(2),None),('adjacent root2',lambda:cbrt(iv(2))[0]**3<2*D**3<cbrt(iv(2))[1]**3,None),('negative',lambda:cbrt(iv(-1)),'CBRT_DOMAIN')])
 ok('EXP_ZERO',lambda:exp_point(0)==ONE)
 e=exp_point(F(1,7));ok('EXP_SMALL',lambda:F(6,7)<F(e[0],D)<=F(e[1],D)<F(6,7)+F(1,98))
 ok('EXP_LARGE',lambda:exp_point(40)==exp_point(41)==CLIPPED and 57*F(7,10)<40)
 def contains_endpoints(f,g):
  l,h=F(639,16),F(641,16);z=g((iv(l)[0],iv(h)[1]));a,b=f(l),f(h)
  return z[0]<=min(a[0],b[0])and z[1]>=max(a[1],b[1])and a[1]>=b[0]
 ok('EXP_CROSSOVER',lambda:contains_endpoints(exp_point,exp_interval))
 ok('ERF_ZERO',lambda:erfc_point(0,p0)==boys_small(0)==ONE)
 z=F(1,7);f=boys_small(z);u=erfc_point(z,p0)
 ok('ERF_SMALL',lambda:F(1)-F(1,21)<=F(f[0],D)<=F(f[1],D)<=1-F(1,21)+F(1,490)and overlap(u,sub(ONE,sc(mul(sqrt(div(iv(z),p0)),f),2))))
 ok('ERFC_LARGE',lambda:erfc_point(40,p0)==erfc_point(41,p0)==CLIPPED)
 ok('ERFC_CROSSOVER',lambda:contains_endpoints(lambda z:erfc_point(z,p0),lambda t:erfc_interval(t,p0)))
 calibration_pins()
 def sc_cal():
  cal.append(calibration_sc());return len(cal)==1
 def fcc_cal():
  cal.append(calibration_fcc());return len(cal)==2
 ok('SC_CALIBRATION',sc_cal);ok('FCC_CALIBRATION',fcc_cal)
 def ivraw(v):return (iv(F(v[0]))[0],iv(F(v[1]))[1])
 ok('DILATION',lambda:len(fullrows)==2 and all(overlap(ivraw(v['proof']['U_total_interval']),ivraw(v['proof']['dilation_interval']))for v in fullrows))
 run('NORMALIZATION',[('positive',lambda:row_gate(iv(F(1,3)),2,-1,-2,2)==(F(3333333334,10**10),F(1666666667,10**10),False),None),('negative',lambda:row_gate(iv(F(-1,3)),2,-1,-2,2)==(F(-3333333333,10**10),F(-3333333333,2*10**10),True),None),('wrong factor',lambda:validate_normalization(1,F(1,2),2,3),'STORAGE_FACTOR'),('wrong physical',lambda:validate_normalization(1,F(1,3),2,2),'STORAGE_FACTOR')])
 bad('LOWER_SANITY',lambda:row_gate(iv(-1),2,0,0,2),'LOWER_SANITY')
 c=[dict(id=x,status='PASS',negative=i%2==0)for i,x in enumerate(FIXED)]
 run('COHORT_SIGN',[('mixed',lambda:(cohort(c,FIXED)or True),None),('omission',lambda:cohort(c[:-1],FIXED),'COHORT_CENSUS'),('invalid',lambda:cohort([dict(c[0],status='BAD')]+c[1:],FIXED),'COHORT_CENSUS')])
 b=proxy();bad('WRITER_PROXY',lambda:validate_proxy(b'X'+b[1:]),'WRITER_PROXY')
 clock=dict(start_ns=10,start_mono_ns=20,hard_ns=10+GENCAP,hard_mono_ns=20+GENCAP,combined_start_ns=10,combined_start_mono_ns=20,combined_hard_ns=10+COMBINED,combined_hard_mono_ns=20+COMBINED)
 run('CLOCKS',[('valid generic',lambda:(clockshape(clock,GENCAP)or phase_live(clock,11,21)or True),None),('valid target',lambda:(clockshape(dict(clock,hard_ns=10+TCAP,hard_mono_ns=20+TCAP),TCAP)or True),None),('hard reset',lambda:clockshape(dict(clock,hard_ns=clock['hard_ns']+1),GENCAP),'PHASE_CLOCK'),('expired wall',lambda:phase_live(clock,clock['hard_ns'],21),'PHASE_CLOCK'),('expired mono',lambda:phase_live(clock,11,clock['hard_mono_ns']),'PHASE_CLOCK')])
 good=(AS,AS,SCR,SCR,EVID,FREE,1,1,0,FREE+100)
 run('RESOURCES',[('valid',lambda:resource_policy(*good),None),('AS',lambda:resource_policy(AS+1,*good[1:]),'RESOURCE_CAP'),('RSS',lambda:resource_policy(AS,AS+1,*good[2:]),'RESOURCE_CAP'),('FSIZE',lambda:resource_policy(AS,AS,SCR+1,*good[3:]),'RESOURCE_CAP'),('scratch',lambda:resource_policy(AS,AS,SCR,SCR+1,*good[4:]),'RESOURCE_CAP'),('evidence',lambda:resource_policy(AS,AS,SCR,SCR,EVID+1,*good[5:]),'RESOURCE_CAP'),('free',lambda:resource_policy(AS,AS,SCR,SCR,EVID,FREE+1,*good[6:]),'RESOURCE_CAP'),('reserve',lambda:resource_policy(*good[:8],EVID,*good[9:]),'RESOURCE_CAP'),('strict bytes',lambda:resource_policy(*good[:7],EVID,0,good[-1]),'RESOURCE_CAP')])
 ex=dict(status='AUTHORIZED-GENERIC-ONLY',claim_commit='TOY',prelock_sha='0'*64,cpu=4);au=dict(clock,**ex)
 run('AUTHORITY',[('valid',lambda:(authcheck(au,ex,set())or True),None),('wrong claim',lambda:authcheck(dict(au,claim_commit='BAD'),ex,set()),'AUTH_SCOPE'),('wrong phase',lambda:authcheck(dict(au,status='AUTHORIZED-TARGET-ONCE'),ex,set()),'AUTH_SCOPE'),('wrong prelock',lambda:authcheck(dict(au,prelock_sha='1'*64),ex,set()),'AUTH_SCOPE'),('missing key',lambda:authcheck({k:v for k,v in au.items()if k!='cpu'},ex,set()),'AUTH_SCOPE')])
 run('ROLE_CLOSURE',[('valid',lambda:(roleclosure(['a','b'],{'a','b'})or True),None),('missing',lambda:roleclosure(['a'],{'a','b'}),'MANIFEST_CLOSURE'),('extra',lambda:roleclosure(['a','b','c'],{'a','b'}),'MANIFEST_CLOSURE'),('duplicate',lambda:roleclosure(['a','b','a'],{'a','b'}),'MANIFEST_CLOSURE')])
 need(done==CONTROL_NAMES,'control roster');return done,details,cal
def Q(g):
 p=g['pilots'];need(type(p)is list and [x['index']for x in p]==[0,1]and all(set(x)=={'index','proof_ns','ingress_ns','writer_ns','bytes'}and all(type(x[k])is int and x[k]>0 for k in ('proof_ns','ingress_ns','writer_ns','bytes'))and x['bytes']<=ROW_CAP for x in p),'pilot timings')
 w=g['writer_proxy'];need(set(w)=={'bytes','sha','writer_ns'}and w['bytes']==ROW_CAP and w['sha']==PROXY_SHA and type(w['writer_ns'])is int and w['writer_ns']>0 and read('GENERIC-WRITER-PROXY.bin')==proxy()and g['row_cap']==ROW_CAP,'writer proxy')
 return 2*(4*max(x['proof_ns']for x in p)+8*max(x['ingress_ns']for x in p)+4*max(w['writer_ns'],*(x['writer_ns']for x in p)))+15*NS
def pilot_binding(rr,i):
 need(set(rr)=={'index','source_bytes','main','pin','roster','row'}and rr['index']==i,'pilot schema');b,p,r=toy(i)
 need(rr['main'].encode('ascii')==b and rr['pin'].encode('ascii')==p and rr['source_bytes']==len(b)and rr['roster']==r,'pilot raw twins');source(b,p,r,True)
 v=rr['row'];q=v['proof'];need(v['id']==r['id']and v['N']==240 and v['N_up']==v['N_dn']==120 and len(q['occupations']['up'])==len(q['occupations']['dn'])==120 and q['pair_count']==2*(120*119//2)and len(q['real_shells'])==len(q['real_histogram'])and len(q['reciprocal_shells'])==len(q['reciprocal_histogram']),'complete pilot')
 if i==0:
  need([x['name']for x in q['generic_control_records']]==CONTROL_NAMES and all(x['status']=='PASS'and x['subchecks']for x in q['generic_control_records'])and len(q['calibrations'])==2,'full control/calibration detail')
 else:need('generic_control_records'not in q and 'calibrations'not in q,'no duplicate details')
def generic():
 records=[];times=[]
 for i in range(2):
  guard();t=time.monotonic_ns();b,p,r=toy(i);source(b,p,r,True);ig=time.monotonic_ns()-t
  t=time.monotonic_ns();v=row(r);enc(v);pr=time.monotonic_ns()-t
  records.append(dict(index=i,source_bytes=len(b),main=b.decode('ascii'),pin=p.decode('ascii'),roster=r,row=v));times.append(dict(index=i,proof_ns=pr,ingress_ns=ig))
 names,details,cal=controls([r['row']for r in records]);need(names==[x['name']for x in J('CONTROLS.json')['controls']],'pinned controls')
 records[0]['row']['proof']['generic_control_records']=details;records[0]['row']['proof']['calibrations']=cal
 for rr,tim in zip(records,times):
  t=time.monotonic_ns();raw=enc(rr['row']);tim['proof_ns']+=time.monotonic_ns()-t;need(len(raw)<=ROW_CAP,'full ROW cap')
  t=time.monotonic_ns();h,n=write_bytes('GENERIC-ROW.tmp',raw);need(h==sha(raw)and n==len(raw),'durable row');os.unlink('GENERIC-ROW.tmp');guard();tim['writer_ns']=time.monotonic_ns()-t;tim['bytes']=n
 h,n=write('GENERIC-PILOT.json',dict(status='PASS',phase='generic',lane=LANE,records=records))
 actual=J('GENERIC-PILOT.json')['records'];need(actual==records,'complete durable pilot')
 for i,rr in enumerate(actual):pilot_binding(rr,i)
 b=proxy();t=time.monotonic_ns();ph,pn=write_bytes('GENERIC-WRITER-PROXY.bin',b);pw=time.monotonic_ns()-t
 g=dict(status='PASS',claim_commit=CLAIM,audit=AUD,lane=LANE,phase='generic',controls=names,pilots=times,pilot_sha=h,pilot_bytes=n,elapsed_ns=elapsed(),writer_proxy=dict(bytes=pn,sha=ph,writer_ns=pw),row_cap=ROW_CAP)
 g['qualification_ns']=Q(g);g['projected_bytes']=size()+PROOF_RESERVE+ROOT_RESERVE
 if not (0<g['elapsed_ns']<GENCAP and 0<g['qualification_ns']<TCAP and g['projected_bytes']<EVID):g['status']='NONADMISSION'
 write('GENERIC.json',g);need(g['status']=='PASS','capacity');guard()
def frozen_generic(a):
 m=manifest('GENERIC-FINAL.sha256',GFINAL,a['generic_final_sha']);need(H('GENERIC-REVIEW.md')==a['generic_review_sha'] and H('TARGET-ADMISSION.json')==a['target_admission_sha'],'generic reviewed pins')
 g=J('GENERIC.json');need(set(g)=={'status','claim_commit','audit','lane','phase','controls','pilots','pilot_sha','pilot_bytes','qualification_ns','elapsed_ns','projected_bytes','writer_proxy','row_cap'},'closed generic summary');q=Q(g);need(g['status']=='PASS' and g['claim_commit']==CLAIM and g['audit']==AUD and g['lane']==LANE and g['phase']=='generic' and g['controls']==CONTROL_NAMES and q==g['qualification_ns']<TCAP and g['elapsed_ns']<GENCAP and g['projected_bytes']<EVID and g['pilot_sha']==m['GENERIC-PILOT.json'] and g['pilot_bytes']==len(read('GENERIC-PILOT.json')),'frozen qualification')
 raw=J('GENERIC-PILOT.json');need(set(raw)=={'status','phase','lane','records'} and raw['status']=='PASS' and raw['phase']=='generic' and raw['lane']==LANE and len(raw['records'])==2,'closed pilot record')
 for i,(rr,tt) in enumerate(zip(raw['records'],g['pilots'])):
  pilot_binding(rr,i);need(len(enc(rr['row']))==tt['bytes'],'durable canonical ROW bytes')
 actual_sizes=census();prior_size=sum(actual_sizes[k] for k in STATIC|ENTRY('GENERIC')|{'GENERIC-PILOT.json','GENERIC-WRITER-PROXY.bin'});reserve=PROOF_RESERVE+ROOT_RESERVE
 need(type(g['elapsed_ns'])is int and 0<g['elapsed_ns']<GENCAP and type(g['projected_bytes'])is int and g['projected_bytes']==prior_size+reserve,'real elapsed and projection')
 rec=J('GENERIC-root-receipt.json');old=J('AUTH-GENERIC.json');clockshape(old,GENCAP);oldpre=manifest('PRELOCK-GENERIC.sha256',STATIC,m['PRELOCK-GENERIC.sha256']);static(oldpre)
 need(set(old)=={'status','claim_commit','claim_git','audit','lane','cpu','checker_sha','review_sha','ownership_sha','prelock_sha',*CLK} and old['prelock_sha']==m['PRELOCK-GENERIC.sha256'] and old['status']=='AUTHORIZED-GENERIC-ONLY','prior authority binding')
 need(all(old[k]==a[k] for k in ('claim_commit','claim_git','audit','lane','cpu','checker_sha','review_sha','ownership_sha',*CLK[4:])),'immutable generic source and aggregate')
 exp=dict(status='PASS',phase='generic',claim_commit=CLAIM,audit=AUD,lane=LANE,checker_sha=a['checker_sha'],review_sha=a['review_sha'],prelock_sha=m['PRELOCK-GENERIC.sha256'],authorization_sha=m['AUTH-GENERIC.json'],exit_code=0,guard_stop=None,result_sha=m['GENERIC.json'],qualification_ns=q)
 need(set(rec)==set(exp)|set(CLK)|{'elapsed_ns','native_sha','observed_exit_epoch_ns','observed_exit_monotonic_ns'} and all(rec[k]==v for k,v in exp.items()) and type(rec['exit_code'])is int and all(rec[k]==old[k] for k in CLK) and h64(rec['native_sha']),'actual root native receipt')
 need(all(type(rec[k])is int for k in ('elapsed_ns','observed_exit_epoch_ns','observed_exit_monotonic_ns')) and rec['elapsed_ns']==max(rec['observed_exit_epoch_ns']-old['start_ns'],rec['observed_exit_monotonic_ns']-old['start_mono_ns']) and 0<rec['elapsed_ns']<GENCAP and old['start_ns']<=rec['observed_exit_epoch_ns']<old['hard_ns'] and old['start_mono_ns']<=rec['observed_exit_monotonic_ns']<old['hard_mono_ns'],'actual generic exit')
 ad=J('TARGET-ADMISSION.json');need(set(ad)=={'status','claim_commit','audit','lane','generics','prior_target',*CLK} and ad['status']=='QUALIFIED-BOTH' and ad['claim_commit']==CLAIM and ad['audit']==AUD and ad['lane']==LANE and all(ad[k]==a[k] for k in CLK) and set(ad['generics'])=={'A','B'},'both reviewed admission')
 keys={'status','final_sha','review_sha','native_sha','root_receipt_sha','qualification_ns','elapsed_ns','start_ns','start_mono_ns','hard_ns','hard_mono_ns','observed_exit_epoch_ns','observed_exit_monotonic_ns'}
 for v in ad['generics'].values():
  need(set(v)==keys and v['status']=='PASS' and all(h64(v[k]) for k in ('final_sha','review_sha','native_sha','root_receipt_sha')) and all(type(v[k])is int for k in keys-{'status','final_sha','review_sha','native_sha','root_receipt_sha'}),'peer metadata')
  clockshape({**v,**{k:a[k] for k in CLK[4:]}},GENCAP)
  need(v['start_ns']<=v['observed_exit_epoch_ns']<v['hard_ns'] and v['start_mono_ns']<=v['observed_exit_monotonic_ns']<v['hard_mono_ns'] and v['elapsed_ns']==max(v['observed_exit_epoch_ns']-v['start_ns'],v['observed_exit_monotonic_ns']-v['start_mono_ns']) and 0<v['elapsed_ns']<GENCAP and 0<v['qualification_ns']<TCAP,'peer original qualification')
 aa,bb=ad['generics']['A'],ad['generics']['B']
 need(aa['start_ns']==a['combined_start_ns'] and aa['start_mono_ns']==a['combined_start_mono_ns'] and aa['observed_exit_epoch_ns']<bb['start_ns'] and aa['observed_exit_monotonic_ns']<bb['start_mono_ns'] and bb['observed_exit_epoch_ns']<a['start_ns'] and bb['observed_exit_monotonic_ns']<a['start_mono_ns'],'serial generic chronology')
 expect=dict(status='PASS',final_sha=a['generic_final_sha'],review_sha=a['generic_review_sha'],native_sha=rec['native_sha'],root_receipt_sha=H('GENERIC-root-receipt.json'),**{k:rec[k] for k in keys-{'status','final_sha','review_sha','native_sha','root_receipt_sha'}})
 need(bb==expect,'own actual generic binding')
 p=ad['prior_target'];need(type(p)is dict and set(p)=={'status','final_sha','review_sha','native_sha','disposition_sha'} and p['status']=='PASS' and all(h64(p[k]) for k in set(p)-{'status'}),'prior A opaque target freeze')
 need(remain()>q and aggregate_remain()>=270*NS and aggregate_remain()>q+30*NS,'fresh target capacity');reserve=PROOF_RESERVE+ROOT_RESERVE;guard(reserve);return PROOF_RESERVE,ROW_CAP
def target(reserve,ceiling):
 rr=roster();lower=list(csv.DictReader(io.StringIO(read('CURRENT-LOWER.csv').decode())));need(len({x['instance']for x in lower})==len(lower),'duplicate lower')
 low={v['instance']:v for v in lower};upper=set()
 for line in read('CURRENT-UPPER.md').decode().splitlines():
  if line.startswith('|'):
   q=line.split('|')[1].strip()
   if q:upper.add(q.strip(chr(96)).split()[0])
 out=[];used=0
 for i,r in enumerate(rr):
  guard(reserve-used+ROOT_RESERVE);main=read(f'SOURCE-{i}-main.json');pin=read(f'SOURCE-{i}-pin.json');source(main,pin,r,False);prior_lower(r,low[r['id']],upper)
  v=row(r);n0=len(enc(v));projection(size(),reserve-used+ROOT_RESERVE,n0);need(n0<=ceiling and used+n0<=reserve-131072,'proof reserve');h,n=write(f'ROW-{i}.json',v);used+=n
  guard(reserve-used+ROOT_RESERVE);out.append(dict(id=v['id'],row_sha=h,bytes=n,status=v['status'],upper_physical=v['upper_physical'],upper_total=v['upper_total'],negative=v['negative']))
 cohort(out,FIXED);count=sum(v['status']=='PASS'for v in out);negatives=sum(v['negative']for v in out)
 summary=dict(status='PASS',claim_commit=CLAIM,audit=AUD,lane=LANE,phase='target',rows=out,qualified_count=count,negative_count=negatives)
 need(count==4 and len(enc(summary))<=131072 and used+len(enc(summary))<=reserve,'fixed summary reserve');write('TARGET.json',summary)
def main():
 global AUTH
 ap=argparse.ArgumentParser();ap.add_argument('--mode',required=True,choices=('generic','target'))
 for k in ('prelock','prelock-sha','auth','auth-sha','root-sentinel'):ap.add_argument('--'+k,required=True)
 x=ap.parse_args();g=x.mode=='generic';phase=x.mode.upper()
 need(Path.cwd().resolve()==Path('/tmp')/STAGE and Path(__file__).resolve()==Path.cwd()/'checker.py','stage')
 need(x.prelock=='PRELOCK-'+phase+'.sha256' and x.auth=='AUTH-'+phase+'.json' and x.root_sentinel==('ROOT-AUTHORIZED-GENERIC-ONLY' if g else 'ROOT-AUTHORIZED-TARGET-ONCE') and h64(x.prelock_sha) and h64(x.auth_sha) and H(x.auth)==x.auth_sha,'authority')
 a=J(x.auth);AUTH=a;base=STATIC if g else TPRE
 expected=dict(status='AUTHORIZED-GENERIC-ONLY' if g else 'AUTHORIZED-TARGET-ONCE',claim_commit=CLAIM,claim_git=CG,audit=AUD,lane=LANE,cpu=CPU,checker_sha=H('checker.py'),review_sha=H('SOURCE-REVIEW.md'),ownership_sha=H('OWNERSHIP.json'),prelock_sha=x.prelock_sha)
 extra=set() if g else {'generic_final_sha','generic_review_sha','target_admission_sha'}
 authcheck(a,expected,extra)
 clockshape(a,GENCAP if g else TCAP)
 need(len(STATIC)==COMMON+3 and len(GFINAL)==60 and len(TPRE)==63 and len(TARGET)==72 and set(census())==base|ENTRY(phase),'entry roles')
 guard();m=manifest(x.prelock,base,x.prelock_sha);static(m)
 if g:generic()
 else:target(*frozen_generic(a))
 guard();need(set(census())==base|ENTRY(phase)|({'GENERIC.json','GENERIC-PILOT.json','GENERIC-WRITER-PROXY.bin'}if g else {f'ROW-{i}.json'for i in range(4)}|{'TARGET.json'}),'output closure')
if __name__=='__main__':
 raise RuntimeError('HARD DISABLED: HEG3D-four B exact independent source review and root sole activation required')

