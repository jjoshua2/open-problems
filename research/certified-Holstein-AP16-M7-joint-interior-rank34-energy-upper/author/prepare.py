import json,hashlib,pathlib,subprocess
from fractions import Fraction as F
P=pathlib.Path('/tmp/ap16_full_rank6'); peer=pathlib.Path('/tmp/ap16_full_rank6_peer')
def sha(p):return hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()
def check(manifest,root):
    for line in open(manifest):
        h,name=line.strip().split(maxsplit=1); assert sha(root/name)==h,(name,h)
assert sha(P/'SHA256SUMS')=='30f5118f101c6d6b0e2985a0d122511f36de0cb6f36cf44a85073abfa15c6aa6'
assert sha(peer/'SHA256SUMS')=='4a7eb3e9ede3776cfec181cecb7008f156d6ae90390b2cb1cc237212deeed50d'
check(P/'SHA256SUMS',P);check(peer/'SHA256SUMS',peer)
for name,path in [('PARENT','/tmp/ap16_center_m5'),('CONTROL','/tmp/ap16_m5_residual'),('SPARSE','/tmp/ap16_m6_selected'),('FULL5','/tmp/ap16_full_rank5'),('FULL7','/tmp/ap16_full_rank7')]:check(P/(name+'.sha256'),pathlib.Path(path))
assert subprocess.check_output(['git','hash-object','DESIGN.md']).decode().strip()=='c024de5146a94f405ed18d36ddc0d73465899a43'
a=json.load(open(P/'parent-exact.json'));N2,M2=map(int,(a['N'],a['M']))
m=json.load(open(P/'moments.json'));g1,g2,h1,h2,s1,s2,cross=map(int,m['moments']);assert h1==cross
N=N2-2*1197*g1+1197**2*g2;M=M2-2*1197*h1+1197**2*h2
assert N>0 and F(M,4*N)==F('-2189202791455174680123978641379889270064078714394/97061028441682215982255377182620108027485707159')
opt=json.load(open(P/'optimization.json'));assert int(opt['optimized']['k'])==-1197 and F(opt['optimized']['meanExact'])==F(M,4*N) and opt['optimized']['groundUpperTicks']==-22554910313674
N0,M0=map(int,open(P/'parent-exact.txt').read().splitlines()[:2]);assert N0==159797463227366285605932279465401257276160 and M0==-14393501610636589242205373148862086261544960
b5=json.load(open('/tmp/ap16_full_rank5/moments.json'));raw,err=map(int,(b5['rawRank5ResidualWeight'],b5['roundingErrorWeight']))
assert b5['Bsha']=='ccd112413f37578c7b9cbe5d9e04a1f86a88ffc56798d9edac5b93853cb0d7ce'
open('parent-exact.txt','w').write('\n'.join(map(str,[N0,M0,N,M,raw,err]))+'\n')
json.dump(dict(N0=str(N0),M0=str(M0),N=str(N),M=str(M),E=str(F(M,4*N)),parentUpperTicks=-22554910313674,oldRaw=str(raw),oldError=str(err)),open('parent-exact.json','w'),indent=2)
print('All pinned parent and nested manifests verified; inherited exact parent E',F(M,4*N))
