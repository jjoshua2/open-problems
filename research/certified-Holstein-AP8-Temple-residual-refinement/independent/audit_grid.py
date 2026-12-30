from fractions import Fraction as F
from pathlib import Path
import json
rows=[x.split() for x in Path('scatter.log').read_text().splitlines()]
assert rows[0]==['census','125970','representatives','192624','expanded','3063060']
author=json.loads(Path('/tmp/ap8_refinement/moments.json').read_text())
for row in rows[1:-1]:
    r,num,*mom=map(int,row)
    assert num==author['ranks'][str(r)]['expanded']
    assert mom[:5]==list(map(int,author['ranks'][str(r)]['m']))
assert len(rows[1:-1])==13
m0,m1,m2,m3,m4,qa2=map(int,rows[-1][1:])
assert [m0,m1,m2,m3,m4]==list(map(int,author['moments'])) and qa2==m2
print('ALL PHYSICAL RANKS 0..12 and five moments MATCH',m0,m1,m2,m3,m4,flush=True)
B=-11177345839943;S=10**12
valid=0;winner=None;ties=[];second=None
def evalk(k):
    x=65536+46*k
    n=m0*x*x+2*m1*x*k+m2*k*k
    h=m1*x*x+2*m2*x*k+m3*k*k
    s=m2*x*x+2*m3*x*k+m4*k*k
    assert n>0 and n*s>=h*h
    if 4*n*B<=S*h:return None
    # Width numerator, denominator (positive): exact cross-product minimization.
    w=S*(n*s-h*h);d=4*n*(4*n*B-S*h)
    return (w,d,k,n,h,s)
for k in range(-16384,16385):
    z=evalk(k)
    if z is None:continue
    valid+=1
    if winner is None: winner=z;ties=[k];continue
    c=z[0]*winner[1]-winner[0]*z[1]
    if c<0:second=winner;winner=z;ties=[k]
    elif c==0:
        ties.append(k)
        if (abs(k),k)<(abs(winner[2]),winner[2]):winner=z
    elif second is None or z[0]*second[1]<second[0]*z[1]:second=z
print('grid count',32769,'valid',valid,'winner',winner[2],'ties',ties)
assert winner[2]==-704 and ties==[-704]
w,d,k,n,h,s=winner
mu=F(h,4*n);var=F(s,16*n)-mu**2;width=F(w,d);beta=F(B,S);l=mu-width
assert width==var/(beta-mu)
lo=(l*S).numerator//(l*S).denominator;hi=-((-mu*S).numerator//(-mu*S).denominator)
sepLo=-10691606481268;sepHi=-10691606481267
assert (lo,hi)==(-11390947910616,-11388276707966)
assert (sepLo-hi,sepHi-lo)==(696670226698,699341429349)
gap=sepHi-lo-(sepLo-hi);assert gap==2671202651
assert gap<=5_000_000_000 and gap>1_000_000_000
base=evalk(0);assert base is not None
# exact comparator of the original and optimized widths; endpoints comparison independent.
assert 2*w*base[1]<base[0]*d
print('exact mean',mu,'var',var,'width',width)
print('ground ticks',lo,hi,'gap ticks',sepLo-hi,sepHi-lo,'gap width ticks',gap)
print('gate .005 PASS; .001 NONWIN; exact 50% narrower PASS')
