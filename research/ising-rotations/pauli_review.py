#!/usr/bin/env python3
"""Independent integer Pauli contraction of the 18 open TFIsing certificates."""
import argparse
import csv
import hashlib
import io
import json
import sys
import tarfile
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt
from pathlib import Path

D = 10_000
SCALE = 10**10
ARCHIVE = 'ade2da55f6b730d69344307045883db41d62972091b1cc9353ca0f1b837f91a7'
OLD_CSV = '7bd44a4d7f0680735c8413564ebe57a5ee1593a2251a7c924293650469e94d8d'


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def graph(n):
    side = isqrt(n)
    check(side**2 == n, 'square')
    coords = [divmod(i, side) for i in range(n)]
    even = {i for i, xy in enumerate(coords) if sum(xy) % 2 == 0}
    edges = []
    for i, j in combinations(range(n), 2):
        a, b = coords[i]
        c, d = coords[j]
        if abs(a-c) + abs(b-d) == 1:
            edges.append((i, j) if i in even else (j, i))
    check(len(edges) == 2*side*(side-1), 'edge count')
    check(all(a in even and b not in even for a, b in edges), 'bipartition')
    return even, edges


def trig(k):
    return D*D-k*k, 2*k*D, D*D+k*k


def conjugate(poly, c, t, k, n):
    """R^dagger P R for R = exp(i u Z_c Y_t / 2), tan(u/2)=k/D.

    Real basis P = X^x Z^z, key x + (z<<n). Anticommuting P gives
    P cos(u) + i P Z_c Y_t sin(u). In the real basis the second sign is
    -(-1)^z_t. All terms use a common denominator.
    """
    cos, sin, den = trig(k)
    xt, zt, xc = 1 << t, 1 << (t+n), 1 << c
    flip = xt | zt | (xc << n)
    mask = xt | zt | xc
    out = {}
    for key, value in poly.items():
        if (key & mask).bit_count() % 2:
            alt = key ^ flip
            out[alt] = out.get(alt, 0) + value*(sin if key & zt else -sin)
            factor = cos
        else:
            factor = den
        out[key] = out.get(key, 0) + value*factor
    return out, den


def contract(poly, i, start, n):
    """Take the local expectation once no further gates touch site i."""
    cos, sin, den = trig(start[i])
    x, z = 1 << i, 1 << (i+n)
    factor = {0: den, x: cos, z: sin, x|z: 0}
    out = {}
    for key, value in poly.items():
        local = key & (x|z)
        value *= factor[local]
        if value:
            reduced = key ^ local
            out[reduced] = out.get(reduced, 0) + value
    return out, den


def pauli_energy(h, even, edges, t, p, q, *, field_only=False):
    """Group the energy by site, assigning each ZZ term to its even site."""
    n = len(t)
    inc = [[] for _ in t]
    for e, (a, b) in enumerate(edges):
        inc[a].append(e)
        inc[b].append(e)
    energy = Q(0)
    for i in range(n):
        den = h.denominator
        poly = {1 << i: -h.numerator}
        if i in even and not field_only:
            for e in inc[i]:
                a, b = edges[e]
                poly[(1 << (n+a)) | (1 << (n+b))] = -den
        # In q, Z on the odd neighbors commutes with all odd controls.
        # Each layer consists of mutually commuting gates. Gates disjoint
        # from its initial support can be moved first and discarded.
        support = {i}
        for e in inc[i]:
            a, b = edges[e]
            support.update((a, b))
            poly, d = conjugate(poly, b, a, q[e], n)
            den *= d
        active = {e for j in support for e in inc[j]}
        order = sorted(active, key=lambda e: (edges[e][int(i in even)], e))
        last = {j: k for k, e in enumerate(order) for j in edges[e]}
        for k, e in enumerate(order):
            a, b = edges[e]
            poly, d = conjugate(poly, a, b, p[e], n)
            den *= d
            for j in (a, b):
                if last[j] == k:
                    poly, d = contract(poly, j, t, n)
                    den *= d
        check(poly.keys() <= {0}, 'dangling Pauli')
        part = Q(poly.get(0, 0), den)
        check(abs(part) <= h + (len(inc[i]) if i in even else 0), 'term norm')
        energy += part
    return energy


def vector_energy(h, edges, t, p, q):
    """Full unnormalized wavefunction, used only on tiny controls."""
    v = [1]*(1 << len(t))
    gates = [(None, i, k) for i, k in enumerate(t)]
    gates += [(a, b, k) for (a, b), k in zip(edges, p, strict=True)]
    gates += [(b, a, k) for (a, b), k in zip(edges, q, strict=True)]
    norm = len(v)
    for c, target, k in gates:
        norm *= D*D+k*k
        for i in range(len(v)):
            if not i & (1 << target):
                j = i + (1 << target)
                s = -k if c is not None and i & (1 << c) else k
                v[i], v[j] = D*v[i]+s*v[j], D*v[j]-s*v[i]
    check(sum(x*x for x in v) == norm, 'state norm')
    zz = x = 0
    for i, value in enumerate(v):
        zz += value**2 * sum((-1)**(((i >> a) ^ (i >> b)) & 1) for a, b in edges)
        x += value * sum(v[i ^ (1 << j)] for j in range(len(t)))
    return -(zz + h*x) / norm


def controls():
    for side in (2, 3):
        n = side*side
        even, edges = graph(n)
        h = Q(29, 10)
        t = [((j*3331+1171) % 18000)-9000 for j in range(n)]
        p = [(j*5277 % 24100)-11921 for j in range(len(edges))]
        q = [(j*2177 % 12500)-6271 for j in range(len(edges))]
        zero = [0]*len(edges)
        for angles in ((t, p, q), (t, zero, q), (t, p, zero), ([0]*n, p, q)):
            check(pauli_energy(h, even, edges, *angles) == vector_energy(h, edges, *angles),
                  'small-graph amplitude comparison')
            check(pauli_energy(Q(1), even, edges, *angles, field_only=True)
                  == vector_energy(Q(1), edges, *angles) - vector_energy(Q(0), edges, *angles),
                  'small-graph slope')
        check(pauli_energy(h, even, edges, [0]*n, zero, zero) == -h*n, 'X+')
        check(pauli_energy(h, even, edges, [D//2]*n, zero, zero)
              == -(Q(16, 25)*len(edges) + Q(3, 5)*h*n), 'tilt')


def separation(h, edges, m):
    """Separable floor and local variance coefficients from the same weights."""
    neighbors = [[] for _ in m]
    for i, j in edges:
        neighbors[i].append(j)
        neighbors[j].append(i)
    floor = V = B = C_local = Q(0)
    for i, weight in enumerate(m):
        d = len(neighbors[i])
        r = Q(sum(m[j] for j in neighbors[i]), weight)
        u = min(Q(1), h/r)
        floor -= h*u + r*(1-u*u)/2
        V += d*u**4/2
        if u < 1:
            B += 8*d*d*u**6/r
            C_local = max(C_local, d*(1+2*u+3*u*u)/r)
    # Rational upper bound on all single-site field norms.
    R = Q(1 + isqrt((10**6 * (16+h*h))//1), 1000)
    check(R*R >= 16+h*h, 'field norm')
    return floor, V, B, C_local+4*R


def variance_constant(gap, M, h, V, B, C):
    """Smallest admissible integer K below M, else use the edge-count bound."""
    check(gap > 0 and 4*(16+h*h)*gap**2 <= M**2, 'edge-count variance bound')

    def sufficient(k):
        b = 2*k/gap-C
        return k >= V and b >= 0 and 4*(k-V)*b >= B

    lo, hi = 0, M
    while hi-lo > 1:
        mid = (hi+lo)//2
        if sufficient(mid):
            hi = mid
        else:
            lo = mid
    check(hi == M or sufficient(hi), 'local variance bound')
    return hi


def digest(blob):
    return hashlib.sha256(blob).hexdigest()


def unique(pairs):
    out = {}
    for key, v in pairs:
        check(key not in out, f'duplicate {key}')
        out[key] = v
    return out


def table(blob):
    return unique((row['instance'], row) for row in csv.DictReader(io.StringIO(blob.decode())))


def controls_and_sources(index):
    controls()
    old = index/'research'/'certified-TFI18-open-fixed-product-uppers'
    archive = (old/'evidence.tar.gz').read_bytes()
    old_csv = (old/'bounds.csv').read_bytes()
    check(digest(archive) == ARCHIVE and digest(old_csv) == OLD_CSV, 'prior evidence')
    prior = table(old_csv)
    ledger = table((index/'BEST_CERTIFIED_LOWER_BOUNDS.csv').read_bytes())
    out = {}
    with tarfile.open(fileobj=io.BytesIO(archive), mode='r:gz') as tar:
        def read(name):
            return tar.extractfile('TFI18-product-upper-20270101/source/'+name).read()
        manifest = json.loads(read('SOURCE-PINS.json'))
        check(manifest['official_commit'] == '05ae8fd7ab5a4e4baf336d4f658590397ecec1fc',
              'instance source revision')
        for short, oid, sha, size in manifest['source']:
            blob = read(short+'.json')
            check(len(blob) == size and digest(blob) == sha, 'instance source bytes')
            git = hashlib.sha1(b'blob %d\0' % size + blob).hexdigest()
            obj = json.loads(blob, parse_float=Q)
            key = 'TFIsing/'+short
            row = prior[key]
            check(git == oid == row['source_git'] and obj['instance_id'] == key, 'identity')
            n, h = int(row['sites']), Q(row['h'])
            check(short.startswith(f'square_{n}_O_') and h == Q(short.split('_')[-1]) > 0,
                  'instance name')
            check([obj[k] for k in ('model','lattice','boundary','n_sites','params')]
                  == ['TFIsing','square','O', n, {'h': h}], 'Hamiltonian')
            even, edges = graph(n)
            check(len(edges) == int(row['edges']), 'prior geometry')
            L = Q(row['lower_total'])
            fixed = min(-h*n, -(16*len(edges) + 15*h*n)/25)
            check(fixed == Q(row['upper_total']) == n*Q(row['upper_site']), 'product control')
            check(L == n*Q(row['lower_site']) < fixed < 0, 'old interval')
            active = ledger[key]
            check(active['status_attribution'] == 'ready' and
                  L == Q(active['storage_total_lower_exact']) == n*Q(active['physical_lower_exact']),
                  'lower endpoint changed, replay against the reservation snapshot')
            out[key] = n, h, even, edges, L, fixed
    check(len(out) == 18 and out.keys() == prior.keys(), 'source membership')
    return out


def fingerprint(value):
    return digest(f'{value.numerator:x}/{value.denominator:x}'.encode())


def review(inputs, folder):
    w = json.loads((folder/'witness.json').read_bytes(), object_pairs_hook=unique)
    claims = table((folder/'results.csv').read_bytes())
    check(inputs.keys() == w.keys() == claims.keys(), 'scope')
    records = []
    points = {}
    for name, (n, h, even, edges, L, fixed) in inputs.items():
        a = w[name]
        for key in ('t', 'm', 'p', 'q'):
            vals = a[key]
            size = n if key in ('t', 'm') else len(edges)
            check(type(vals) == list and len(vals) == size
                  and all(type(v) == int for v in vals), name+' '+key)
        check(min(a['m']) > 0, 'Young weights')
        e = pauli_energy(h, even, edges, a['t'], a['p'], a['q'])
        slope = pauli_energy(Q(1), even, edges, a['t'], a['p'], a['q'], field_only=True)
        check(abs(slope) <= n and abs(e-h*slope) <= len(edges), 'component norms')
        floor, V, B, C = separation(h, edges, a['m'])
        U = Q(-((-e*SCALE)//1), SCALE)
        F = Q((floor*SCALE)//1, SCALE)
        check(L < e <= U < F <= floor <= fixed < 0, name+' separation')
        width = (U-L)/(-U)
        check(100*width < 1, 'relative width')
        gap = F-U
        M = len(edges)
        K = variance_constant(gap, M, h, V, B, C)
        delta = gap*gap/(gap*gap+K)
        check(0 < delta < 1, 'overlap exclusion')
        proposed = dict(L=L, U_fixed=fixed, U=U, U_site=U/n, separable_floor=F,
                        sep_gap=gap, relative_width=width)
        check(all(Q(claims[name][k]) == v for k, v in proposed.items()), name+' result mismatch')
        points.setdefault(n, {})[h] = (L, F, e-h*slope, slope)
        records.append(dict(instance=name, U=U, separable_floor=F,
                            edges=M, K=K,
                            edge_exclusion=gap*gap/(gap*gap+M),
                            min_weight_outside_ground=delta,
                            exact_energy_sha256=fingerprint(e),
                            exact_separable_bound_sha256=fingerprint(floor),
                            slope=Q((slope*SCALE)//1, SCALE), slope_sha256=fingerprint(slope)))
    field_intervals(points, folder)
    return records


def field_intervals(points, folder):
    """Cross-check adjacent witness lines against lower and separable chords."""
    with (folder/'bands.csv').open() as f:
        bands = unique(((int(r['side']), Q(r['left_h']), Q(r['right_h'])), r)
                       for r in csv.DictReader(f))
    for side, grid in [(11, '2 2.5 2.8 2.9 3 3.1 3.2'), (21, '2 2.5 2.8 2.9 3 3.1 3.2 3.5')]:
        n = side**2
        M = 2*side*(side-1)
        fields = sorted(points[n])
        check(fields == list(map(Q, grid.split())), 'field grid')
        for a, b in zip(fields, fields[1:]):
            band = bands.pop((side, a, b))
            L0, F0, intercept0, slope0 = points[n][a]
            L1, F1, intercept1, slope1 = points[n][b]
            check(slope0 > slope1, 'slope order')
            cross = (intercept1-intercept0)/(slope0-slope1)
            check(a < cross < b, 'crossing')
            gap = n*Q(band['sep_gap_per_site'])
            width = Q(band['relative_width'])
            check(gap > 0 and 4*(16+b*b)*gap**2 <= M**2, 'uniform edge bound')
            check(0 < width < Q('0.013'), 'uniform width')
            gaps = []
            widths = []
            for h in (a, cross, b):
                U = min(intercept0+h*slope0, intercept1+h*slope1)
                L = ((b-h)*L0+(h-a)*L1)/(b-a)
                F = ((b-h)*F0+(h-a)*F1)/(b-a)
                check(L < U < F < 0 and F-U >= gap, 'field separation')
                check(U-L <= -U*width, 'field width')
                gaps.append(F-U)
                widths.append((U-L)/(-U))
            check(min(gaps)-gap < Q(n, SCALE) and width-max(widths) < Q(1, SCALE),
                  'outward rounding')
    check(not bands, 'unexpected field interval')


def main():
    argv = argparse.ArgumentParser(description=__doc__)
    here = Path(__file__).resolve().parent
    argv.add_argument('--index', type=Path, default=here.parent.parent)
    argv.add_argument('--folder', type=Path, default=here)
    args = argv.parse_args()
    results = review(controls_and_sources(args.index), args.folder)
    writer = csv.DictWriter(sys.stdout, fieldnames=list(results[0]), lineterminator='\n')
    writer.writeheader()
    writer.writerows(results)


if __name__ == '__main__':
    main()
