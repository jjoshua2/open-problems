import json,os,pathlib
from fractions import Fraction as F
s=pathlib.Path(os.environ.get('AP16_SPARSE_DIR','/tmp/ap16_m6_selected'));c=pathlib.Path(os.environ.get('AP16_CONTROL_DIR','/tmp/ap16_m5_residual'));f=pathlib.Path(os.environ.get('AP16_FULL5_DIR','/tmp/ap16_full_rank5'))
r=json.load(open(s/'correction.json'));q=json.load(open(s/'score.json'));N0,M0,S0=map(int,[r['N'],r['M'],r['S']]);assert F(M0,4*N0)==F(q['meanExact']) and F(N0*S0-M0*M0,16*N0*N0)==F(q['varianceExact'])
b=json.load(open(f/'moments.json'));o=json.load(open(f/'optimization.json'));g1,g2,h1,h2,s1,s2,cross=map(int,b['moments']);assert h1==cross
D=65536;k=-1177;assert o['optimized']['k']==k
N=D*D*N0+2*D*k*g1+k*k*g2;M=D*D*M0+2*D*k*h1+k*k*h2;S=D*D*S0+2*D*k*s1+k*k*s2
mu=F(M,4*N);V=F(N*S-M*M,16*N*N);assert mu==F(o['optimized']['meanExact']) and V==F(o['optimized']['varianceExact']) and o['optimized']['groundUpperTicks']==-22530571009756
old=json.load(open(c/'moments.json'));rr=old['ranks'][-1];assert rr['rank']==7
prime7=8*1086**2*int(rr['moments'][4])
v=r['ranks'][1];assert v['rank']==7
nd,hc,hc2,hd,sc,sd=map(int,v['moments'])
n7=D*D*nd;m7=D*D*(hc+hc2+hd);s7=D*D*(prime7+2*sc+sd)
raw=N*N*s7-2*N*M*m7+M*M*n7;total=N*N*S-N*M*M
assert 0<raw<=total
with open('parent-exact.txt','w') as z:
 z.write(f'{N0}\n{M0}\n{S0}\n{N}\n{M}\n{S}\n{raw}\n{b["Bsha"]}\n{b["ABsha"]}\n')
 for t in r['ranks']:z.write(f'{t["rows"]} {t["moments"][5]}\n')
open('parent-exact.json','w').write(json.dumps({'N':str(N),'M':str(M),'S':str(S),'meanExact':str(mu),'varianceExact':str(V),'rank7Raw':str(raw),'totalRaw':str(total),'rank7PercentExact':str(100*F(raw,total))},indent=2)+'\n')
