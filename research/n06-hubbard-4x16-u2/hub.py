"""N-06: Hubbard 4x16 cylinder (PO) host states and Lanczos steps. Conventions: site i = x*ly + y,
PO = periodic in x (lx=4), open in y (ly=16); Nf electrons per spin; configuration = (up mask, dn mask)."""
import math, numpy as np

def bonds(lx, ly, bc="PO"):
    bx, by = (bc[0], bc[1]) if len(bc) == 2 else (bc, bc)
    out = []
    for x in range(lx):
        for y in range(ly):
            i = x * ly + y
            for dx, dy in ((1, 0), (0, 1)):
                xx, yy = x + dx, y + dy
                if dx and xx >= lx:
                    if bx == "O": continue
                    xx %= lx
                if dy and yy >= ly:
                    if by == "O": continue
                    yy %= ly
                j = xx * ly + yy
                if i != j: out.append((i, j))
    return out

def adjacency(n, bs):
    adj = [[] for _ in range(n)]
    for i, j in bs:
        adj[i].append(j); adj[j].append(i)
    return adj

def popcount(m): return bin(m).count("1")

def between_sign(mask, i, j):
    lo, hi = (i, j) if i < j else (j, i)
    inner = mask & (((1 << hi) - 1) ^ ((1 << (lo + 1)) - 1))
    return -1 if popcount(inner) & 1 else 1

def connected(up, dn, adj, U):
    """list of ((up', dn'), <x'|H|x>) for x' != x, and diagonal."""
    out = []
    for spin, m in ((0, up), (1, dn)):
        for i in range(64):
            if not (m >> i) & 1: continue
            for j in adj[i]:
                if (m >> j) & 1: continue
                s = between_sign(m, i, j)
                m2 = m ^ (1 << i) ^ (1 << j)
                out.append(((m2, dn) if spin == 0 else (up, m2), -float(s)))
    D = popcount(up & dn)
    return out, U * D

def hops_of(up, dn, adj):
    """hops as (spin, i, j, fermion sign)"""
    out = []
    for spin, m in ((0, up), (1, dn)):
        mm = m
        while mm:
            i = (mm & -mm).bit_length() - 1; mm &= mm - 1
            for j in adj[i]:
                if (m >> j) & 1: continue
                out.append((spin, i, j, between_sign(m, i, j)))
    return out
