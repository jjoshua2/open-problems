from fractions import Fraction as F
# each anchor physical T/Tref, a, mu_ref,R_ref, Lphys 
W=[(F(1),F(1),F('.155007252'),F('1.357688689'),F('-.81741107')),(F(1),F(1),F('.1442485'),F('1.393858'),F('-.81823381')),(F(68,45),F(3,4),F('.244526030'),F('1.331228814'),F('-.98503947')),(F(23,45),F(3,2),F('.065133109'),F('1.425584106'),F('-.52585465'))]
def pressure(a,w):
 tau,a0,mu,R,L=w
 A=mu/a0**2-F(3,5)/(a0*R)
 C=F(3,80)*R**2/a0
 B=L-A+C;s=(a0/a)**3
 return A+B/s-C*s
anchors={F(0):F('-.530661869'),F('.5'):F('-2.633437')/4,F(1):F('-.81741107'),F(2):F('-.297648')*4}
def L0(g):
 if g<=F('.5'):return (1-2*g)*F('.27623764')+2*g*F('.1252875')
 return F('.3502875')-F('.45')*g
def L1(g):
 a,b=(F(0),F('.5')) if g<=F('.5') else ((F('.5'),F(1)) if g<=1 else (F(1),F(2)));u=(g-a)/(b-a)
 return anchors[a]*(1-u)+anchors[b]*u
def old(a,t):
 theta=t*a*a
 if theta>1:return None
 if theta==0:return L0(a)/a**2
 if theta==1:return L1(a)/a**2
 l=max(F(0),(a-2*(1-theta))/theta);u=min(F(2),a/theta)
 opts=[l,u]+[x for x in (F('.5'),F(1),(a-F('.5')*(1-theta))/theta) if l<=x<=u]
 return max((1-theta)*L0((a-theta*x)/(1-theta))+theta*L1(x) for x in opts)/a**2
def U(a,t):
 K=F('.763143205828');S=F('-1.266480344354');C=F('-.191065489890')
 Ksea=F('.276238');Csea=F('-.2290825')
 Ki=F('.781172130520');Si=F('-1.311833991865');Ci=F('-.086924699237')
 theta=t*a*a
 out=min(K+theta*S+a*C,Ksea+a*Csea,Ki+theta*Si+a*Ci)/a**2
 return min(out,F('-.6955687')) if a==1 and t==1 else out

import json
from mpmath import iv
iv.dps=50;I=iv.mpf
def v(x):return I(x.numerator)/x.denominator
def lower(x):
 s,m,e,b=x._mpi_[0];return F((-1 if s else 1)*m*(1<<max(e,0)),1<<max(-e,0))
def fl(x,n=10**9):return F((x*n).numerator//(x*n).denominator,n)
def ideal(a,t,mu):
 theta=t*a*a;T=v(theta)*(9*iv.pi/32)**(I(2)/3)/2;beta=1/T;b=F('.94')*theta
 assert T>v(F('.45')*theta) and T<v(F('.47')*theta)
 h=F(1,1000);K=F(18); M=v(mu); tot=I(0)
 for i in range(int(K/h)):
  l=h*i;r=l+h;tot+=v(h*r*r)*iv.log(1+iv.exp(beta*(M-v(l*l/2))))
 tail=iv.exp(beta*M-v(K*K/b))*v(b*K/2+b*b/(4*K))
 n=3/(32*iv.pi)
 P=T/(iv.pi**2)*(tot+tail)
 return fl(lower((M-P/n-v(a)*I('.898334805074170')/2)/v(a*a)))
M=json.loads("{\"3/4:23/45\":\"0.42456102\",\"3/4:1\":\"0.309174695\",\"3/4:68/45\":\"0.11507063\",\"4/5:23/45\":\"0.412895313\",\"4/5:1\":\"0.263411056\",\"4/5:68/45\":\"0.018744347\",\"9/10:23/45\":\"0.381243037\",\"9/10:1\":\"0.145855494\",\"9/10:68/45\":\"-0.221447958\",\"1:23/45\":\"0.336537321\",\"1:1\":\"-0.009880447\",\"1:68/45\":\"-0.529835362\",\"11/10:23/45\":\"0.276663205\",\"11/10:1\":\"-0.207427026\",\"11/10:68/45\":\"-0.911480168\",\"6/5:23/45\":\"0.199764632\",\"6/5:1\":\"-0.44993188\",\"6/5:68/45\":\"-1.370820981\",\"7/5:23/45\":\"-0.011446567\",\"7/5:1\":\"-1.080635157\",\"7/5:68/45\":\"-2.538046765\",\"3/2:23/45\":\"-0.148498134\",\"3/2:1\":\"-1.473574922\",\"3/2:68/45\":\"-3.25278111\"}")
M.update(json.loads("{\"3/4:41/40\":\"0.301263661\",\"3/4:5/4\":\"0.222387574\",\"3/4:63/40\":\"0.086471799\",\"3/4:19/10\":\"-0.071814648\",\"4/5:37/40\":\"0.292375316\",\"4/5:6/5\":\"0.176949689\",\"9/10:47/20\":\"-1.007253234\",\"9/10:27/10\":\"-1.385990955\",\"9/10:59/20\":\"-1.671636646\",\"3/2:5/8\":\"-0.412789484\",\"3/2:9/10\":\"-1.166381158\"}"))
rows=[]
for k,m in M.items():
 a,t=map(F,k.split(':'));L=ideal(a,t,F(m));O=old(a,t)
 from_prior={
 (F('3/4'),F(68,45)):F('-1.207977556'),(F('3/2'),F(23,45)):F('-.62639621'),
 (F('3/2'),F(1)):F('-1.433937003')}
 base=max([L,from_prior.get((a,t),L)]+([O] if O is not None else [])+[pressure(a,w) for w in W[:2] if w[0]==t])
 new=max([base]+[pressure(a,w) for w in W[2:] if w[0]==t])
 nonorm=[W[2][:-1]+(F('-.98506745'),),W[3][:-1]+(F('-.52586464'),)]
 mid=max([base]+[pressure(a,w) for w in nonorm if w[0]==t]);assert new>=mid
 rows.append({'a':str(a),'t':str(t),'mu':m,'free_basic':str(L),'old_surface':str(O) if O is not None else None,'base':str(base),'matched_no_norm':str(mid),'new':str(new),'improved':new>base})
 print(k,'base',float(base),'new',float(new),flush=True)
def ext(a,t,anchors):
 u=U(a,t);sl=max([F(0)]+[(l-u)/(t-x) for x,l in anchors if x<t]);su=min([(u-l)/(x-t) for x,l in anchors if x>t])
 el=max([L0(a)/a**2]+[(t*l-x*u)/(t-x) for x,l in anchors if x<t]);eu=min([(x*u-t*l)/(x-t) for x,l in anchors if x>t])
 assert sl<=su and el<=eu
 return [sl,su,el,eu]
results=[]
for a in sorted({F(x['a']) for x in rows}):
 # Exact all possible cross-section breakpoints of prior two-level convex hull.
 xs={F(0),1/a**2}
 for g0 in (F(0),F('.5'),F(2)):
  for g1 in (F(0),F('.5'),F(1),F(2)):
   if g0!=g1:
    th=(a-g0)/(g1-g0)
    if 0<th<1:xs.add(th/a**2)
 common=[(x,old(a,x)) for x in sorted(xs)]
 B=common+[(F(x['t']),F(x['base']))for x in rows if F(x['a'])==a]
 N=common+[(F(x['t']),F(x['new']))for x in rows if F(x['a'])==a]
 M0=common+[(F(x['t']),F(x['matched_no_norm']))for x in rows if F(x['a'])==a]
 for t in map(F,['.125','.25','.375','.5','.625','.75','1','1.25','1.4']):
  b=ext(a,t,B);n=ext(a,t,N);m=ext(a,t,M0);assert n[0]>=m[0]>=b[0] and n[1]<=m[1]<=b[1] and n[2]>=m[2]>=b[2] and n[3]<=m[3]<=b[3];assert n[0]>=b[0] and n[1]<=b[1] and n[2]>=b[2] and n[3]<=b[3]
  results.append({'rs':str(2*a),'t_over_Tref':str(t),'old':list(map(str,b)),'new':list(map(str,n)),'matched_no_norm':list(map(str,m)),'norm_wins':[n[i]!=m[i]for i in range(4)],'wins':[n[i]!=b[i]for i in range(4)],'rescue_entropy':b[0]==0 and n[0]>0})
print('JSON',json.dumps({'anchors':rows,'rows':results}))
