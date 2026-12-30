import json,os,pathlib
from fractions import Fraction as F
s=pathlib.Path(os.environ.get('AP16_SPARSE_DIR','/tmp/ap16_m6_selected'));c=pathlib.Path(os.environ.get('AP16_CONTROL_DIR','/tmp/ap16_m5_residual'));f=pathlib.Path(os.environ.get('AP16_FULL5_DIR','/tmp/ap16_full_rank5'));r7=pathlib.Path(os.environ.get('AP16_FULL7_DIR','/tmp/ap16_full_rank7'))
r=json.load(open(s/'correction.json'));q=json.load(open(s/'score.json'));N0,M0,S0=map(int,[r['N'],r['M'],r['S']]);assert F(M0,4*N0)==F(q['meanExact']) and F(N0*S0-M0*M0,16*N0*N0)==F(q['varianceExact'])
b=json.load(open(f/'moments.json'));o=json.load(open(f/'optimization.json'));g1,g2,h1,h2,s1,s2,cross=map(int,b['moments']);assert h1==cross
D=65536;k=-1177;assert o['optimized']['k']==k
N=D*D*N0+2*D*k*g1+k*k*g2;M=D*D*M0+2*D*k*h1+k*k*h2;S=D*D*S0+2*D*k*s1+k*k*s2
assert F(M,4*N)==F(o['optimized']['meanExact']) and F(N*S-M*M,16*N*N)==F(o['optimized']['varianceExact'])
old=json.load(open(c/'moments.json'));rr=old['ranks'][-1];assert rr['rank']==7
prime7=8*1086**2*int(rr['moments'][4]);v=r['ranks'][1];assert v['rank']==7
nd,hc,hc2,hd,sc,sd=map(int,v['moments']);n7=D*D*nd;m7=D*D*(hc+hc2+hd);s7=D*D*(prime7+2*sc+sd)
raw7=N*N*s7-2*N*M*m7+M*M*n7;assert 0<raw7<=N*N*S-N*M*M
m7r=json.load(open(r7/'moments.json'));o7=json.load(open(r7/'optimization.json'));k7=-947;assert o7['optimized']['k']==k7
g1,g2,h1,h2,s1,s2,cross=map(int,m7r['moments']);assert h1==cross
N2=N+2*k7*g1+k7*k7*g2;M2=M+2*k7*h1+k7*k7*h2;S2=S+2*k7*s1+k7*k7*s2
mu=F(M2,4*N2);V=F(N2*S2-M2*M2,16*N2*N2);assert mu==F(o7['optimized']['meanExact']) and V==F(o7['optimized']['varianceExact']) and o7['optimized']['groundUpperTicks']==-22541861316752
# Exact rank6 reconstruction, per-rank asymmetric cross moments must both be included in M.
rr=old['ranks'][6];assert rr['rank']==6;m0,m1,m2,m3,m4,cr=map(int,rr['moments']);x,k0=-32204,-1086
n6=8*(x*x*m0+2*x*k0*m1+k0*k0*m2);m6=8*(x*x*m1+x*k0*(m2+cr)+k0*k0*m3);s6=8*(x*x*m2+2*x*k0*m3+k0*k0*m4)
v=r['ranks'][0];assert v['rank']==6;nd,hc,hc2,hd,sc,sd=map(int,v['moments']);n6+=nd;m6+=hc+hc2+hd;s6+=2*sc+sd
v=b['ranks'][-1];assert v['rank']==6;g1,g2,h1,h2,s1,s2,cross=map(int,v['moments']);n6=D*D*n6+2*D*k*g1+k*k*g2;m6=D*D*m6+D*k*(h1+cross)+k*k*h2;s6=D*D*s6+2*D*k*s1+k*k*s2
v=m7r['ranks'][0];assert v['rank']==6;g1,g2,h1,h2,s1,s2,cross=map(int,v['moments']);n6+=2*k7*g1+k7*k7*g2;m6+=k7*(h1+cross)+k7*k7*h2;s6+=2*k7*s1+k7*k7*s2
raw6=N2*N2*s6-2*N2*M2*m6+M2*M2*n6;total=N2*N2*S2-N2*M2*M2;assert 0<raw6<=total
with open('parent-exact.txt','w') as z:
 z.write(f'{N0}\n{M0}\n{S0}\n{N}\n{M}\n{S}\n{raw7}\n{b["Bsha"]}\n{b["ABsha"]}\n')
 for t in r['ranks']:z.write(f'{t["rows"]} {t["moments"][5]}\n')
 z.write(f'{N2}\n{M2}\n{S2}\n{raw6}\n{m7r["B7sha"]}\n')
 for t in m7r['ranks'][:2]:z.write(' '.join(t['moments'])+'\n')
open('parent-exact.json','w').write(json.dumps({'N':str(N2),'M':str(M2),'S':str(S2),'meanExact':str(mu),'varianceExact':str(V),'rank6Raw':str(raw6),'totalRaw':str(total),'rank6PercentExact':str(100*F(raw6,total))},indent=2)+'\n')
