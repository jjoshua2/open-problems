from fractions import Fraction as F
import json, math,hashlib,pathlib,sys
P=pathlib.Path('../ap16_partial_displacement_m4')
I=pathlib.Path('../ap16_partial_displacement_m4_peer')
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def taylor():
 x=F(9,16);u=F(1);s=u
 for j in range(1,102):
  u*=(-x)/j;s+=u
  if j==100:hi=s
 lo=s;assert 0<lo<hi and hi-lo==x**101/math.factorial(101)
 return lo,hi
def floor(x):return x.numerator//x.denominator
def ceil(x):return -floor(-x)
lo,hi=taylor()
if sys.argv[1]=='prepare':
 assert sha(P/'SHA256SUMS')=='91d3c546c59f673c9640828b0200411c7ece9277f7d2ce724a73b7f4c9ee13ab'
 assert sha(I/'FINAL.sha256')=='91cb9913eb8def65d5f4064a6df6f9127832147a14b856ae70cd7884e9f3206e'
 for d,m in [(P,'SHA256SUMS'),(I,'FINAL.sha256')]:
  for line in (d/m).read_text().splitlines():
   h,n=line.split(maxsplit=1);assert sha(d/n)==h,n
 assert sha(P/'q.tsv')=='e4689502a52a8a2446a3d7ca9d79e3c45d733b4a10c5681e6ff0decaffcb1cd8'
 assert floor(lo*2**48)==floor(hi*2**48)
 pathlib.Path('zhat.txt').write_text(str(floor(lo*2**48))+'\n')
 print('Frozen parent/peer full manifests and dyadic exp verified')
 sys.exit(0)
p=json.loads((P/'moments.json').read_text());pp=json.loads((I/'independent-score.json').read_text())
for k in ['N','M0','M1','L']:assert str(p[k])==str(pp[k]),k
m=json.load(open('moments.json'));L=int(m['L']);L0=int(p['L']);assert L%L0==0
assert m['cross']['M0']==m['reverse']['M0'] and m['cross']['M1']==m['reverse']['M1']
N0=5*int(p['N']);N1=int(m['self']['N']);assert N1==int(m['cross']['N']) and N0==int(m['reverse']['N'])
M0=[5*int(p['M0']),int(m['cross']['M0']),int(m['self']['M0'])]
M1=[5*int(p['M1'])*(L//L0)**2,int(m['cross']['M1']),int(m['self']['M1'])]
oldlo=F(pp['exactLower']);oldhi=F(pp['exactUpper']); assert oldlo==min((F(M0[0],2)+x*F(M1[0],L*L))/(4*N0) for x in (lo,hi))
oldU=ceil(oldhi*10**12);assert oldU==-22607569846232
zhat=F(int(pathlib.Path('zhat.txt').read_text()),2**48)
a,b,d=[F(m0,2)+zhat*F(m1,L*L) for m0,m1 in zip(M0,M1)];assert N0>0 and N1>0 and b>0
D=2**24
def f(c):return b*N0+(d*N0-a*N1)*c-b*N1*c*c
l=-2**44;h=0;assert f(F(l,D))<0<f(F(h,D))
while h-l>1:
 k=(h+l)//2
 if f(F(k,D))<0:l=k
 else:h=k
assert h==l+1 and f(F(l,D))<0<=f(F(h,D))
mid=F(l+h,2*D);k=l if f(mid)>=0 else h
bsha=sha(pathlib.Path('B.tsv'));assert bsha==pathlib.Path('B.sha256').read_text().split()[0]
candidate=dict(D=D,k=k,rootLowerTick=l,rootUpperTick=h,rootLowerSign=str(f(F(l,D))),rootUpperSign=str(f(F(h,D))),midpointSign=str(f(mid)),Bsha=bsha,Q4sha=sha(P/'q.tsv'),zhat=str(zhat),N=[str(N0),str(N1)],M0=list(map(str,M0)),M1=list(map(str,M1)),L=L)
pathlib.Path('candidate.json').write_text(json.dumps(candidate,indent=2)+'\n')
pathlib.Path('CANDIDATE.sha256').write_text(sha(pathlib.Path('candidate.json'))+'  candidate.json\n')
# sole candidate frozen above; exact physical score now
N=D*D*N0+k*k*N1;P0=D*D*M0[0]+2*D*k*M0[1]+k*k*M0[2];P1=D*D*M1[0]+2*D*k*M1[1]+k*k*M1[2]
Elo,Ehi=sorted((F(P0,2)+x*F(P1,L*L))/(4*N) for x in (lo,hi));U=ceil(Ehi*10**12);gain=oldlo-Ehi;dg=oldU-U
res=dict(N=str(N),M0=str(P0),M1=str(P1),L=L,expLower=str(lo),expUpper=str(hi),exactLower=str(Elo),exactUpper=str(Ehi),upperTicks=U,upperDisplay=f'{U/1e12:.12f}',trueGainLower=str(gain),trueGainDisplay=float(gain),directedGainTicks=dg,material=bool(gain>=F(1,100) and dg>=10**10),strictSecondary=bool(gain>0 and dg>0),incumbentLower=str(oldlo),incumbentUpperTicks=oldU)
pathlib.Path('score.json').write_text(json.dumps(res,indent=2)+'\n');print('Exact U',res['upperDisplay'],'gain',float(gain),'material',res['material'],'strict',res['strictSecondary'],'k/D',k,D)
