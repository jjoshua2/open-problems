from common import *
import struct
for line in Path('CANDIDATE.sha256').read_text().splitlines():
 h,n=line.split();assert sha(n)==h
def fp32bin(lo,hi):
 mid=(lo+hi)/2;b=struct.unpack('>I',struct.pack('>f',float(mid)))[0]
 f=lambda u:F(struct.unpack('>f',struct.pack('>I',u))[0])
 v=f(b);nb=[f(b-1),f(b+1)];a=(v+min(nb))/2;c=(v+max(nb))/2
 ok=(lo>a or (lo==a and b%2==0)) and (hi<c or (hi==c and b%2==0))
 return dict(unique=ok,bits=f'0x{b:08x}' if ok else None,value=str(v) if ok else None,bin_lower=str(a),bin_upper=str(c))
def interval(lo,hi):
 l=F((lo*10**12)//1,10**12);u=F(-((-hi*10**12)//1),10**12);assert l<=lo<=hi<=u
 return dict(lower=str(lo),upper=str(hi),lo=str(l),hi=str(u),lo_display=float(l),hi_display=float(u),width=str(u-l),width_pass=u-l<=F(1,10**7),fp32=fp32bin(l,u))
out={};receipt=[]
for name,nu,nd,K,seed,pole in sectors:
 states,index,diags,edges,W,rec=basis(J,nu,nd,K)
 tsv(name+'-M19-basis.tsv',[(i,*s,diags[i],W[i]) for i,s in enumerate(states)])
 tsv(name+'-M19-edges.tsv',edges)
 raw=[tuple(map(int,r.split())) for r in Path(name+'-q.tsv').read_text().splitlines()]
 native=[F(float(r.split()[1])) for r in Path(name+'-native.tsv').read_text().splitlines()]
 assert len(raw)==len(native) and len(raw)==sum(x+y+z<=M for em,x,y,z in states)
 q=[0]*len(states)
 for i,(j,em,x,y,z,v) in enumerate(raw):
  assert i==j and states[i]==(em,x,y,z) and x+y+z<=M
  a=native[i]*10**12;sg=-1 if a<0 else 1;a=abs(a);assert v==sg*((2*a.numerator+a.denominator)//(2*a.denominator))
  q[i]=v
 assert max(map(abs,q))==10**12 and all(q[i]==0 for i,s in enumerate(states) if sum(s[1:])==J)
 # Exact integer Hq at ALL M19 states, including exterior.
 Hq=[v*d for v,d in zip(q,diags)]
 for i,j,sg,n,*_ in edges:
  assert W[i]==W[j]*n
  Hq[j]+=sg*n*q[i];Hq[i]+=sg*q[j]
 N0=sum(w*v*v for w,v in zip(W,q));H1=sum(w*v*y for w,v,y in zip(W,q,Hq));H2=sum(w*y*y for w,y in zip(W,Hq))
 assert N0>0 and H2*N0>=H1*H1
 leak=sum(W[i]*Hq[i]**2 for i,s in enumerate(states) if sum(s[1:])==J)
 mu=F(H1,N0);var=F(H2,N0)-mu*mu;assert mu<pole and var>=0
 lo=mu-var/(pole-mu);hi=mu
 res=interval(lo,hi);res.update(norm=N0,H1=H1,H2=H2,leak=leak,mu=str(mu),variance=str(var),variance_display=float(var),pole=str(pole),q_sha=sha(name+'-q.tsv'))
 out[name]=res;receipt.append(rec)
 tsv(name+'-full-moments.tsv',[(i,*s,W[i],q[i],Hq[i]) for i,s in enumerate(states)])
for key,n in [('neutral_singlet_gap','singlet'),('spin_gap','triplet')]:
 lo=F(out[n]['lower'])-F(out['ground']['upper']);hi=F(out[n]['upper'])-F(out['ground']['lower']);assert 0<lo<=hi
 out[key]=interval(lo,hi)
out['all_five_widths_pass']=all(out[n]['width_pass'] for n in ('ground','singlet','triplet','neutral_singlet_gap','spin_gap'))
out['all_five_fp32_unique']=all(out[n]['fp32']['unique'] for n in ('ground','singlet','triplet','neutral_singlet_gap','spin_gap'))
out['prior_full_poles_reused']=True;out['new_pole']=False
dump('score-census.json',receipt);dump('result.json',out);print(json.dumps(out,indent=2))
