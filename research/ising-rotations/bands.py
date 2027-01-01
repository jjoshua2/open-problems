"""Cross-check overlap proof and extend the brackets between adjacent fields."""
import csv,hashlib,json,sys
from collections import defaultdict
from math import isqrt
from pathlib import Path
from verify import graph, F, check, inputs, energy, down, sep_floor

def fingerprint(x):
    return hashlib.sha256(f'{x.numerator:x}/{x.denominator:x}'.encode()).hexdigest()

def exclusion(h,nbr,m,G):
    R=F(isqrt(int(10**6*(16+h*h)))+1,1000)
    M=sum(map(len,nbr))//2
    V=B=C=F(0)
    for i,row in enumerate(nbr):
        d=len(row)
        r=F(sum(m[j] for j in row),m[i])
        u=min(F(1),h/r)
        V+=d*u**4/2
        if u<1:
            B+=8*d*d*u**6/r
            C=max(C,d*(1+2*u+3*u*u)/r)
    C+=4*R
    check(2*R*G<=M)
    for K in range(V.__ceil__(),M):
        if 2*K/G>=C and 4*(K-V)*(2*K/G-C)>=B:
            return K
    return M

def get_data(repo,review=None):
    root=Path(__file__).parent
    data=defaultdict(dict)
    witness=json.loads((root/'witness.json').read_bytes())
    rows=inputs(repo)
    if review:
        peer={r['instance']:r for r in csv.DictReader(open(review))}
        check(rows.keys()==peer.keys())
    for r in csv.DictReader((root/'results.csv').read_text().splitlines()):
        k=r['instance']
        s,h,L,_=rows[k]
        w=witness[k]
        _,nbr=graph(s)
        E,slope=energy(s,h,nbr,w['t'],w['p'][0],w['q'][0])
        S=sep_floor(h,nbr,w['m'])
        U=-down(-E)
        G=down(S)-U
        K=exclusion(h,nbr,w['m'],G)
        check(U==F(r['U']) and down(S)==F(r['separable_floor']))
        if review:
            p=peer[k]
            check(fingerprint(E)==p['exact_energy_sha256'])
            check(fingerprint(S)==p['exact_separable_bound_sha256'])
            check(fingerprint(slope)==p['slope_sha256'] and down(slope)==F(p['slope']))
            check(K==int(p['K']) and G**2/(G**2+K)==F(p['min_weight_outside_ground']))
        data[s][h]=(L,down(S),E,slope)
    check(sum(map(len,data.values()))==18)
    return data

def bands(data):
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow(['side','left_h','right_h','sep_gap_per_site','relative_width'])
    for s,d in sorted(data.items()):
        fields=sorted(d)
        for h,k in zip(fields,fields[1:]):
            l,f,e,m=d[h]; r,g,v,n=d[k]
            candidates=[F(0),F(1)]
            if m!=n:
                x=(v+n*(h-k)-e)/((m-n)*(k-h))
                if 0<x<1: candidates.append(x)
            gaps=[]; widths=[]
            for x in candidates:
                U=min(e+m*x*(k-h),v+n*(x-1)*(k-h))
                L=l+x*(r-l)
                G=f+x*(g-f)-U
                check(L<U<0)
                gaps.append(G/(s*s))
                widths.append((U-L)/(-U))
            out.writerow([s,h,k,down(min(gaps)),-down(-max(widths))])

if __name__=='__main__':
    bands(get_data(*sys.argv[1:]))
