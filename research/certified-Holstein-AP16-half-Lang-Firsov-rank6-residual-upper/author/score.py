from fractions import Fraction as F
import json, math,hashlib,pathlib,sys
P=pathlib.Path('../ap16_partial_displacement_rank5')
Q=pathlib.Path('../ap16_partial_displacement_m4')
I=pathlib.Path('../ap16_partial_displacement_rank5_peer')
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
 assert sha(P/'SHA256SUMS')=='9df979e47fd972b741609e4d1e58515538acdcd21c27233bd068b3b1263e0cf3'
 assert sha(I/'SHA256SUMS')=='9b5967fe0674f42e6d085fb8989380490251a98333f9cccb38bc5f2346d8b8a9'
 for d,m in [(P,'SHA256SUMS'),(I,'SHA256SUMS')]:
  for line in (d/m).read_text().splitlines():
   h,n=line.split(maxsplit=1);assert sha(d/n)==h,n
 assert sha(Q/'q.tsv')=='e4689502a52a8a2446a3d7ca9d79e3c45d733b4a10c5681e6ff0decaffcb1cd8'
 assert sha(P/'B.tsv')=='36cf19854dd730c7c39f124c44d427a0731532a1a9490a361e65f40969a89758'
 assert sha(P/'candidate.json')=='2dc75860bc12c8dca166d5b69a08b54db7eae6d5d2a8a9ee64b857a786041fd8'
 assert sha(I/'INDEPENDENT.sha256')=='b9d3f2ae3c268e062a5f7ed2de2d2e485a70a00d1c43211226ecd2b1b2e90451'
 assert floor(lo*2**48)==floor(hi*2**48)
 pathlib.Path('zhat.txt').write_text(str(floor(lo*2**48))+'\n')
 print('Frozen parent/peer full manifests and dyadic exp verified')
 sys.exit(0)
p=json.loads((P/'score.json').read_text());pp=json.loads((I/'independent-score.json').read_text())
for k in ['N','M0','M1','L']:assert str(p[k])==str(pp[k]),k
m=json.load(open('moments.json'));L=int(m['L']);L0=int(p['L']);assert L%L0==0
D=2**24;K5=-33250099
for j in range(2):
 for x in ('M0','M1'):assert m['cross'][j][x]==m['reverse'][j][x]
N0=6*int(p['N']);N1=int(m['self']['N']);assert N1==int(m['cross'][0]['N'])==int(m['cross'][1]['N'])
M0=[6*int(p['M0']),D*int(m['cross'][0]['M0'])+K5*int(m['cross'][1]['M0']),int(m['self']['M0'])]
M1=[6*int(p['M1'])*(L//L0)**2,D*int(m['cross'][0]['M1'])+K5*int(m['cross'][1]['M1']),int(m['self']['M1'])]
oldcan=json.loads((P/'candidate.json').read_text());assert oldcan['D']==D and oldcan['k']==K5
assert int(m['reverse'][0]['N'])*D*D+int(m['reverse'][1]['N'])*K5*K5==N0
oldlo=F(pp['exactLower']);oldhi=F(pp['exactUpper']); assert oldlo==min((F(M0[0],2)+x*F(M1[0],L*L))/(4*N0) for x in (lo,hi))
oldU=ceil(oldhi*10**12);assert oldU==-22640623742729
zhat=F(int(pathlib.Path('zhat.txt').read_text()),2**48)
a,b,d=[(F(m0,2)+zhat*F(m1,L*L))/c for m0,m1,c in zip(M0,M1,[D*D,D,1])];G0=F(N0,D*D);assert G0>0 and N1>0 and b>0
D=2**24
def f(c):return b*G0+(d*G0-a*N1)*c-b*N1*c*c
l=-2**44;h=0;assert f(F(l,D))<0<f(F(h,D))
while h-l>1:
 k=(h+l)//2
 if f(F(k,D))<0:l=k
 else:h=k
assert h==l+1 and f(F(l,D))<0<=f(F(h,D))
mid=F(l+h,2*D);k=l if f(mid)>=0 else h
bsha=sha(pathlib.Path('B6.tsv'));assert bsha==pathlib.Path('B6.sha256').read_text().split()[0]
candidate=dict(D=D,k5=K5,k6=k,rootLowerTick=l,rootUpperTick=h,rootLowerSign=str(f(F(l,D))),rootUpperSign=str(f(F(h,D))),midpointSign=str(f(mid)),B6sha=bsha,B5sha=sha(P/'B.tsv'),Q4sha=sha(Q/'q.tsv'),zhat=str(zhat),N=[str(N0),str(N1)],M0=list(map(str,M0)),M1=list(map(str,M1)),L=L)
pathlib.Path('candidate.json').write_text(json.dumps(candidate,indent=2)+'\n')
pathlib.Path('CANDIDATE.sha256').write_text(sha(pathlib.Path('candidate.json'))+'  candidate.json\n')
# sole candidate frozen above; exact physical score now
N=N0+k*k*N1;P0=M0[0]+2*k*M0[1]+k*k*M0[2];P1=M1[0]+2*k*M1[1]+k*k*M1[2]
Elo,Ehi=sorted((F(P0,2)+x*F(P1,L*L))/(4*N) for x in (lo,hi));U=ceil(Ehi*10**12);gain=oldlo-Ehi;dg=oldU-U
res=dict(N=str(N),M0=str(P0),M1=str(P1),L=L,expLower=str(lo),expUpper=str(hi),exactLower=str(Elo),exactUpper=str(Ehi),upperTicks=U,upperDisplay=f'{U/1e12:.12f}',trueGainLower=str(gain),trueGainDisplay=float(gain),directedGainTicks=dg,material=bool(gain>=F(1,100) and dg>=10**10),strictSecondary=bool(gain>0 and dg>0),incumbentLower=str(oldlo),incumbentUpperTicks=oldU)
pathlib.Path('score.json').write_text(json.dumps(res,indent=2)+'\n');print('Exact U',res['upperDisplay'],'gain',float(gain),'material',res['material'],'strict',res['strictSecondary'],'k/D',k,D)
