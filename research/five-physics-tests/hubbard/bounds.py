"""Exhaustive local hop counts on small sectors, and independent checks on all data rows."""
from itertools import product
from math import sqrt,cos,pi
import csv
for L in (4,6,8,10):
    many=0
    for x in product(range(4),repeat=L): # bit mask per site
        if sum(a.bit_count() for a in x)!=L:continue
        m=x.count(3)
        assert m==x.count(0)
        counts=[0,0,0]
        for i in range(L):
            j=(i+1)%L
            for a,b in [(x[i],x[j]),(x[j],x[i])]:
                for bit in (1,2):
                    if a&bit and not b&bit:
                        r=(b+bit==3)-(a==3)
                        counts[r+1]+=1
        assert counts[0]<=4*m and counts[1]<=4*m and counts[2]<=2*L
        many+=1
    print('all half-filled occupations',L,many)
# Removing the seam only removes possible hops.
rows=list(csv.DictReader(open('summary.csv')))
assert len(rows)==57
for r in rows:
    L,U=int(r['N']),int(r['U'])
    a=[2*pi*i/L if r['boundary']=='P' else pi*(i+1)/(L+1) for i in range(L)]
    k=4*sum(sorted(map(cos,a),reverse=True)[:L//2])/L
    c=4/(sqrt(U*U+16)+U)
    assert 0<c<=1 and 4*c*c/256+4*sqrt(8*c*c/256)<c
    e,b,p,d,f,loc=[float(r[s]) for s in ['E','K','p0','density','cross','local']]
    assert abs(f-2*e*p/b)<2e-8
    assert -e/L+1e-8>=max(c,k-U/4) and -b/L<k+1e-8
    assert abs((1-loc)*b)<=4*L*d+1e-8
    assert f<=2*4.**(-int(L*c*c/256))+1e-8
    if U:
        bound=1-4*(1-max(c,k-U/4)/k)/U
        assert loc+1e-8>=bound>=1-1/k-1e-8
    if U==4 and (L,r['boundary']) in [(4,'O'),(10,'P')]:
        assert abs(f-(.80234284 if L==4 else .33784559))<1e-6
print('57 numerical checks passed')
print('bulk lower bounds all positive U, U=4',1-pi/4,pi*(sqrt(2)-1)/4)
for U in [0,2,4,8,12]:
    sel=[r for r in rows if r['boundary']=='P' and int(r['U'])==U and int(r['N'])%4==2]
    assert len(sel)==3
    drift=[abs(float(sel[-1][k])-float(sel[0][k])) for k in ['cross','local']]
    print('ring 6 to 14 absolute change',U,*drift)
