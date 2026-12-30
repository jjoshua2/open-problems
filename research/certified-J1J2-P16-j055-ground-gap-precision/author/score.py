from common import *
import struct
for line in Path('CANDIDATE.sha256').read_text().splitlines():
 h,n=line.split();assert sha(n)==h
# Establish exact rational bins; do not trust rounded float as proof.
def fp32bin(lo,hi):
 mid=(lo+hi)/2
 b=struct.unpack('>I',struct.pack('>f',float(mid)))[0]
 f=lambda u:F(struct.unpack('>f',struct.pack('>I',u))[0])
 v=f(b);nb=[f(b-1),f(b+1)];a=(v+min(nb))/2;c=(v+max(nb))/2
 ok=(lo>a or (lo==a and b%2==0)) and (hi<c or (hi==c and b%2==0))
 return dict(unique=ok,bits=f'0x{b:08x}' if ok else None,value=str(v) if ok else None,bin_lower=str(a),bin_upper=str(c))
full={};Hfull={};out={}
for name,pole in [('A1',F(-8214,1000)),('B1',F(-8193,1000))]:
 q=dict(tuple(map(int,r.split())) for r in Path(name+'-q.tsv').read_text().splitlines());assert sorted(q)==reps[name]
 native={int(r.split()[0]):F(float(r.split()[1])) for r in Path(name+'-native.tsv').read_text().splitlines()}
 for s,z in q.items():
  v=native[s]*10**12;sgn=-1 if v<0 else 1;v=abs(v);assert z==sgn*((2*v.numerator+v.denominator)//(2*v.denominator))
 assert max(map(abs,q.values()))==10**12
 x={s:c*q[r] if c else 0 for s,(r,c) in maps[name].items()}
 y={s:sum(z*x[t] for t,z in row(s).items()) for s in words}
 flips=sum(len(row(s))-1 for s in words);assert flips==439296
 for s in words:
  r,c=maps[name][s];assert y[s]==c*y[r] if c else y[s]==0
 full[name]=x;Hfull[name]=y
 tsv(name+'-full-moments.tsv',[(s,x[s],y[s]) for s in words])
 norm=sum(v*v for v in x.values());h1=sum(x[s]*y[s] for s in words);h2=sum(v*v for v in y.values())
 assert norm>0 and h2*norm>=h1*h1
 mu=F(h1,80*norm);var=F(h2,80**2*norm)-mu*mu
 assert mu<pole and var>=0
 lower=mu-var/(pole-mu);upper=mu
 lo=F((lower*10**12)//1,10**12);hi=F(-((-upper*10**12)//1),10**12);assert lo<=lower<=upper<=hi
 out[name]=dict(norm=norm,H80=h1,H80sq=h2,mu=str(mu),var=str(var),var_display=float(var),pole=str(pole),lower=str(lower),upper=str(upper),lo=str(lo),hi=str(hi),lo_display=float(lo),hi_display=float(hi),raw_lo=str(4*lo),raw_hi=str(4*hi),raw_width=str(4*(hi-lo)),physical_fp32=fp32bin(lo,hi),raw_fp32=fp32bin(4*lo,4*hi),raw_width_pass=4*(hi-lo)<=F(1,10**7))
assert sum(full['A1'][s]*full['B1'][s] for s in words)==0
assert sum(full['A1'][s]*Hfull['B1'][s] for s in words)==0
# Direct exact Temple fractions before outward gap tick.
gaplo=F(out['B1']['lower'])-F(out['A1']['upper']);gaphi=F(out['B1']['upper'])-F(out['A1']['lower'])
gl=F((gaplo*10**12)//1,10**12);gh=F(-((-gaphi*10**12)//1),10**12)
assert 0<gl<=gaplo<=gaphi<=gh
out['gap']=dict(lower=str(gaplo),upper=str(gaphi),lo=str(gl),hi=str(gh),lo_display=float(gl),hi_display=float(gh),raw_lo=str(4*gl),raw_hi=str(4*gh),raw_width=str(4*(gh-gl)),physical_fp32=fp32bin(gl,gh),raw_fp32=fp32bin(4*gl,4*gh),raw_width_pass=4*(gh-gl)<=F(1,10**7))
out['primary']=out['A1']['raw_width_pass'];out['secondary']=out['B1']['raw_width_pass'] and out['gap']['raw_width_pass'];out['prior_poles_reused']=True;out['nominal_ED_discovery']=False
dump('result.json',out);print(json.dumps(out,indent=2))
