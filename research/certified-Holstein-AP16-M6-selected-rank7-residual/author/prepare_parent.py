import json,os,pathlib
from fractions import Fraction as F
parent=pathlib.Path(os.environ.get('AP16_CONTROL_DIR','/tmp/ap16_m5_residual'))
r=json.load(open(parent/'moments.json'));a,b,c,d,e,check=map(int,r['moments']);assert c==check
x=-32204;k=-1086
N=x*x*a+2*x*k*b+k*k*c
M=x*x*b+2*x*k*c+k*k*d
S=x*x*c+2*x*k*d+k*k*e
mu=F(M,4*N);V=F(N*S-M*M,16*N*N)
ctl=json.load(open(parent/'optimization.json'))['optimized'];assert ctl['k']==k and F(ctl['meanExact'])==mu and F(ctl['varianceExact'])==V
rank7=r['ranks'][-1];assert rank7['rank']==7 and all(int(rank7['moments'][j])==0 for j in (0,1,2,3,5))
rank7score=k*k*int(rank7['moments'][4])
open('parent-exact.txt','w').write(f'{8*N}\n{8*M}\n{8*S}\n{rank7score}\n')
open('parent-exact.json','w').write(json.dumps({'N8':str(8*N),'M8':str(8*M),'S8':str(8*S),'rank7Score7':str(rank7score),'mu':str(mu),'variance':str(V)},indent=2)+'\n')
