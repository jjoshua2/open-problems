from fractions import Fraction as F
from pathlib import Path
import hashlib, re, subprocess
def hs(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
ref='/tmp/ap8_refine_peer'
pole='/tmp/ap8_stronger_peer'
assert hs(ref+'/SHA256SUMS')=='84554e378d190c6ee0f4eccccbb321e947347ccc0efb490dbd188066d79965cd'
assert hs(pole+'/FINAL.sha256')=='27b43b4ca2dcd1c699d04df039ec5f32db9cb1c540cff7879beeb1cb530d12ac'
subprocess.run(['sha256sum','-c','SHA256SUMS'],cwd=ref,check=True)
subprocess.run(['sha256sum','-c','FINAL.sha256'],cwd=pole,check=True)
x=re.search(r'exact mean (\S+) var (\S+) width (\S+)',Path(ref+'/audit_grid.log').read_text());assert x
mu,var=map(F,x.groups()[:2]);beta=F(-111,10)
assert beta>mu and var>0
exact_l=mu-var/(beta-mu)
scale=10**12
def down(x):x*=scale;return x.numerator//x.denominator
def up(x):return -down(-x)
lo,hi=down(exact_l),up(mu)
sep_lo,sep_hi=-10691606481268,-10691606481267
gl,gu=sep_lo-hi,sep_hi-lo
assert (lo,hi,gl,gu,gu-gl)==(-11390231215833,-11388276707966,696670226698,698624734566,1954507868)
print('exact mu',mu,'exact variance',var,'beta',beta,'exact lower',exact_l,'exact width',mu-exact_l)
print('ground ticks',lo,hi,'class gap ticks',gl,gu,'gap width ticks',gu-gl)
print('D8: refined trial = (65536 + k*(4H+46))*q, k=-704; H commutes with simultaneous D8; invariant q => invariant refined trial. No new spectra or scoring.')
