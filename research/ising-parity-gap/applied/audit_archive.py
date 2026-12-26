"""Independent integer audit of the archived open-square Temple bounds.

No external packages. Use Python 3.10+. The two gap tables supply candidate
thresholds. It checks absolute even and odd thresholds from scratch. Neither
the ground floor nor the excitation gaps need to be trusted for the five
energy brackets, the full gap, or the diagnostic caps.
"""
import argparse
import csv
import hashlib
import io
import json
import tarfile
from fractions import Fraction as Q
from functools import cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
INSTANCES = [(3, '0.5'), (4, '1'), (4, '2'), (4, '3'), (4, '3.5')]


@cache
def orbits(L, xbasis=False, odd=False):
    # Walk the orbits using generators, in order of the least word. The
    # 3x3 source used just the diagonal reflection of a 4x4 corner.
    n = L*L
    flip = (1<<n)-1
    sites = list(range(n))
    trans = [1 << (i//L+L*(i%L)) for i in sites]
    mirror = [1 << (L*(i//L)+L-1-i%L) for i in sites]
    neighbors = [(1<<i)+(1<<(i-1)) for i in sites if i%L]
    neighbors += [(1<<i)+(1<<(i-L)) for i in sites if i>=L]
    edge_mask = sum(1<<i for i in sites if (i+1)%L)
    ranks = {}
    rows = []
    for s in range(1<<n):
        if s in ranks or (xbasis and s.bit_count()%2 != odd):
            continue
        todo = [s]
        count = 0
        while todo:
            w = todo.pop()
            if w in ranks:
                assert ranks[w] == len(rows)
                continue
            ranks[w] = len(rows)
            count += 1
            todo.append(sum(trans[i] for i in sites if (w>>i)&1))
            if L == 4:
                todo.append(sum(mirror[i] for i in sites if (w>>i)&1))
            if not xbasis:
                todo.append(w^flip)
        if xbasis:
            diag = 2*s.bit_count()-n
        else:
            walls = ((s^(s>>1)) & edge_mask).bit_count()
            walls += ((s^(s>>L)) & ((1<<(n-L))-1)).bit_count()
            diag = 2*walls-2*L*(L-1)
        rows.append((s,count,diag))
    assert len(ranks) == 1<<(n-int(xbasis))
    if not xbasis:
        assert all(ranks[w] == ranks[w^flip] for w in ranks)
    moves = neighbors if xbasis else [1<<i for i in sites]
    return [(count,diag,[ranks[s^b] for b in moves]) for s,count,diag in rows]


def certify_threshold(L,k,threshold,xbasis,odd=False):
    # In even parity delete the aligned Z pair or X vacuum. Keep all odd X words.
    # Integer Gauss-Seidel proposes v. The exact test is (B-tI)v >= 0.
    # Lifting the orbit-constant positive v checks every retained word because
    # the moves and diagonal commute with every generator. No spatial sector
    # restriction is needed for the PSD implication.
    rows = orbits(L,xbasis,odd)
    a,b = (k,2) if xbasis else (2,k)
    t,q = threshold.numerator, threshold.denominator
    ratios = [(i,a*d*q-2*t,js) for i,(_,d,js) in enumerate(rows) if i or odd]
    assert min(x for _,x,_ in ratios)>0
    v = ([] if odd else [0])+[10**45]*len(ratios)
    for it in range(3000):
        for i,den,js in ratios:
            v[i] = (b*q*sum(map(v.__getitem__,js))+den-1)//den
        if it%8 == 7 and all(v[i]*den >= b*q*sum(map(v.__getitem__,js)) for i,den,js in ratios):
            assert min(v[i] for i,_,_ in ratios) > 0
            return it+1
    raise ArithmeticError('Threshold did not certify')


def trial(row, L, k, published, low, high, gap, even):
    rows = orbits(L)
    v = row['v']
    assert len(v) == len(rows) and all(type(x) is int and x > 0 for x in v)
    assert row['p'] == [row['q'], Q(k*row['q'],2)]
    # Apply denominator-scaled H to one representative per orbit. The
    # multiplicities below are the exact number of physical words.
    mult = [s for s,_,_ in rows]
    y = [2*d*x-k*sum(v[j] for j in js) for x,(_,d,js) in zip(v,rows)]
    norm = sum(w*x*x for w,x in zip(mult,v))
    mu = Q(sum(w*x*hx for w,x,hx in zip(mult,v,y)),2*norm)
    assert mu == Q(row['up'])/row['q'] == published
    def squared_residual(t):
        p,q = t.numerator,t.denominator
        return Q(sum(w*(q*hx-2*p*x)**2 for w,x,hx in zip(mult,v,y)),4*q*q*norm)
    variance = squared_residual(mu)
    assert variance > 0 and low < mu < high < low+gap < low+even
    def miss(t):
        return 1-(t-mu)**2/squared_residual(t)
    # The product (H-E0)(H-t) is positive semidefinite in this sector.
    t = low+even
    temple = t-squared_residual(t)/(t-mu)
    assert low < temple < mu
    return dict(rayleigh_total=mu,variance=variance,temple_total_lo=temple,
                energy_only_miss_hi=(mu-low)/gap, residual_full_miss_hi=miss(low+gap),
                residual_even_miss_hi=miss(t))


def table(rows,*cols):
    result = {}
    for r in rows:
        key = tuple(r.pop(c) for c in cols)
        assert key not in result
        result[key] = {k:Q(x) for k,x in r.items()}
    return result


def verify(a):
    def read(path,*cols):
        with path.open(newline='') as f:
            return table(csv.DictReader(f),*cols)
    intervals = read(a.intervals,'L','h')
    gaps = read(a.gaps,'L','h')
    assert set(intervals) == set(gaps) == {(str(L),h) for L,h in INSTANCES}
    raw = b''.join((a.archive / f'proofs.tar.gz.part{i:02d}').read_bytes() for i in range(10))
    assert hashlib.sha256(raw).hexdigest() == '7d80c7d0d033ca47d80be01425716d4f77a74598a9f36098ddf983f5ae85793b'
    versions = {}
    with tarfile.open(fileobj=io.BytesIO(raw),mode='r:gz') as bundle:
        for label,suffix in [('final',''),('coarse','_coarse')]:
            entries = json.load(bundle.extractfile('direct_witnesses'+suffix+'.json'))
            with io.TextIOWrapper(bundle.extractfile('square_bounds'+suffix+'.csv')) as f:
                published = {r['id']:Q(r['pauli_total_upper']) for r in csv.DictReader(f)
                             if r['pauli_total_upper']}
            assert len(entries) == len(published) == len(INSTANCES)
            versions[label] = {r['id']:(r,published[r['id']]) for r in entries}

    records,best = {},{}
    for L,h in INSTANCES:
        name = f'TFIsing/square_{L*L}_O_{h}'
        k = int(Q(h)*2)
        assert Q(k,2) == Q(h)
        s = intervals[str(L),h]
        low,high,gap = [s[c]/10**18 for c in ('even_lo','even_hi','gap_lo')]
        plus = gaps[str(L),h]['even_gap_lo']/10**6
        # Certify absolute thresholds first. The even subspace deleting
        # one direction bounds E1+ by interlacing. The entire odd subspace
        # is checked in X coordinates. Temple then proves the ground floor,
        # and the trial energy proves the ceiling, justifying both gaps.
        it1 = certify_threshold(L,k,high+plus,k>=4)
        it2 = certify_threshold(L,k,high+gap,True,True)
        bounds = {}
        for label,source in versions.items():
            row,up = source[name]
            assert row['L']==L and Q(row['h'])==Q(h)
            diag = trial(row,L,k,up,low,high,gap,plus)
            records[name,label] = diag
            bounds[label] = diag['temple_total_lo'],diag['rayleigh_total']
            assert diag['residual_even_miss_hi'] < Q(1387,10**25)
        lo = max(left for left,right in bounds.values())
        hi = min(right for left,right in bounds.values())
        winners = [label for label in bounds if bounds[label] == (lo,hi)]
        assert winners
        winner = 'tie' if len(winners)==2 else winners[0]
        best[name,winner] = dict(total_lo=lo,total_hi=hi,site_lo=lo/(L*L),
                                 site_hi=hi/(L*L),width_total=hi-lo)
        print(name, winner, 'even/odd sweeps', it1, it2, flush=True)
    assert records == read(a.records,'instance','version')
    assert best == read(a.best,'instance','version')
    print('Exact match for all ten diagnostics and five brackets.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive', type=Path, default=HERE.parent.parent/'certified-tfising-finite')
    p.add_argument('--records', type=Path, default=HERE/'archived.csv')
    p.add_argument('--best', type=Path, default=HERE/'best.csv')
    p.add_argument('--intervals', type=Path, default=HERE.parent/'intervals.csv')
    p.add_argument('--gaps', type=Path, default=HERE.parent/'even_gap.csv')
    verify(p.parse_args())
