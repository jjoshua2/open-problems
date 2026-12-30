from common import *
import struct
h,n=Path('CANDIDATE.sha256').read_text().split();assert n=='q.tsv' and h==sha(n)
states,ix,edges=basis(J);n=len(states);assert n==42504 and states[0]==(0,0,0,0,0)
diags=[diag(s,1) for s in states];d5=[diag(s,5) for s in states];W=[metric(s,J) for s in states]
assert all(w>0 for w in W) and all(W[i]*C==W[j]*B*v for i,j,k,v in edges)
tsv('M19-basis.tsv',[(i,*s,diags[i],W[i]) for i,s in enumerate(states)]);tsv('M19-edges.tsv',edges)
raw=[tuple(map(int,r.split())) for r in Path('q.tsv').read_text().splitlines()]
native=[F(float(r.split()[1])) for r in Path('native.tsv').read_text().splitlines()]
assert len(raw)==len(native)==math.comb(M+5,5)
q=[0]*n
for i,r in enumerate(raw):
 j,*s,v=r;assert i==j and tuple(s)==states[i] and sum(s)<=M
 a=native[i]*10**12;sg=-1 if a<0 else 1;a=abs(a);assert v==sg*((2*a.numerator+a.denominator)//(2*a.denominator))
 q[i]=v
assert all(q[i]==0 for i,s in enumerate(states) if sum(s)==J) and max(map(abs,q))==10**12
Hq=[v*d for v,d in zip(q,diags)]
for i,j,k,v in edges:Hq[j]-=B*v*q[i];Hq[i]-=C*q[j]
N0=sum(w*v*v for w,v in zip(W,q));H1=sum(w*v*y for w,v,y in zip(W,q,Hq));H2=sum(w*y*y for w,y in zip(W,Hq))
assert N0>0 and H2*N0>=H1*H1
ext=sum(W[i]*Hq[i]**2 for i,s in enumerate(states) if sum(s)==J)
tsv('m1-full-moments.tsv',[(i,*s,W[i],q[i],Hq[i]) for i,s in enumerate(states)])
# Literal complete mirrored m5 map and separate row gather.
mirror=[ix[tuple(reversed(s))] for s in states];assert all(mirror[mirror[i]]==i and W[i]==W[mirror[i]] and diags[i]==d5[mirror[i]] for i in range(n))
es=set(edges)
assert all((mirror[i],mirror[j],6-k,v) in es for i,j,k,v in edges)
q5=[q[i] for i in mirror];H5=[]
for i,s in enumerate(states):
 r=sum(s);z=d5[i]*q5[i]
 for k,v in enumerate(s):
  if r<J:
   t=list(s);t[k]+=1;z-=C*q5[ix[tuple(t)]]
  if v>0:
   t=list(s);t[k]-=1;z-=B*v*q5[ix[tuple(t)]]
 H5.append(z)
assert all(Hq[i]==H5[mirror[i]] for i in range(n))
N5=sum(w*v*v for w,v in zip(W,q5));A5=sum(w*v*y for w,v,y in zip(W,q5,H5));S5=sum(w*y*y for w,y in zip(W,H5))
assert (N5,A5,S5)==(N0,H1,H2)
tsv('m5-full-moments.tsv',[(i,*s,W[i],q5[i],H5[i]) for i,s in enumerate(states)])
mu=F(H1,B*N0);var=F(H2,B*B*N0)-mu*mu;pole=F(-26,10);assert var>=0 and mu<pole
lower=mu-var/(pole-mu);upper=mu
def fp32bin(lo,hi):
 mid=(lo+hi)/2;b=struct.unpack('>I',struct.pack('>f',float(mid)))[0]
 f=lambda u:F(struct.unpack('>f',struct.pack('>I',u))[0])
 v=f(b);nb=[f(b-1),f(b+1)];a=(v+min(nb))/2;c0=(v+max(nb))/2
 ok=(lo>a or (lo==a and b%2==0)) and (hi<c0 or (hi==c0 and b%2==0))
 return dict(unique=ok,bits=f'0x{b:08x}' if ok else None,value=str(v) if ok else None,bin_lower=str(a),bin_upper=str(c0))
def interval(lo,hi):
 l=F((lo*10**12)//1,10**12);u=F(-((-hi*10**12)//1),10**12);assert l<=lo<=hi<=u
 return dict(lower=str(lo),upper=str(hi),lo=str(l),hi=str(u),lo_display=float(l),hi_display=float(u),width=str(u-l),width_pass=u-l<=F(1,10**7),fp32=fp32bin(l,u))
eg0=F('-3.000756231017');eg1=F('-3.000756231014')
assert eg0<=eg1<lower
first=interval(lower,upper);gap=interval(lower-eg1,upper-eg0)
result=dict(q_sha=h,rank=M,full_rank=J,M18_states=len(raw),M19_states=n,M19_creation=len(edges),G=G,D=D,C=C,B=B,norm=N0,H1=H1,H2=H2,leak=ext,mu=str(mu),variance=str(var),variance_display=float(var),pole=str(pole),first=first,gap=gap,prior_ground_interval=[str(eg0),str(eg1)],m5_mirror=True,ground_unchanged=True,first_doublet_inherited=True,all_widths_pass=first['width_pass'] and gap['width_pass'],all_FP32_unique=first['fp32']['unique'] and gap['fp32']['unique'])
dump('result.json',result);print(json.dumps(result,indent=2))
