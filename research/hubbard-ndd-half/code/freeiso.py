import numpy as np
from free import orbitals_open, orbitals_periodic, corr

def wick_expect(G, ops):
    # ops: list of (creation?, site) in operator order, one spin
    # Use recursive Wick for fermions. Simpler: use determinant formula for <prod c^dag c>
    # We'll use full contraction enumeration.
    n=len(ops)
    if n%2: return 0
    # recursive
    def rec(lst):
        if not lst:
            return 1.0+0j
        a=lst[0]
        total=0
        for k in range(1,len(lst)):
            b=lst[k]
            # contraction <a b>
            sign=-1 if (k-1)%2 else 1
            val=contract(a,b)
            if val==0:
                continue
            rest=lst[1:k]+lst[k+1:]
            total += sign*val*rec(rest)
        return total
    def contract(a,b):
        ca,ia=a; cb,ib=b
        # G_ij = <c_i^dag c_j>
        if ca and not cb:
            return G[ia, ib]
        if (not ca) and cb:
            # <c_i c_j^dag> = delta - <c_j^dag c_i>
            return (1.0 if ia==ib else 0.0) - G[ib, ia]
        return 0.0
    return rec(ops)

def n_ops(site):
    return [(True, site), (False, site)]

def expect_product_n(G, sites):
    # expectation of product of n_site for distinct sites, same spin
    ops=[]
    for s in sites:
        ops += n_ops(s)
    return wick_expect(G, ops).real

# Better compute occupation probabilities by inclusion over patterns using determinants of correlations.
# Use enumeration of assignments for 3 sites, each spin.

def site_probs_three(G, i, left, right):
    # Compute probabilities for occupations of sites left, i, right for one spin by evaluating
    # projectors. Use exact enumeration via Wick on number operators and holes.
    # We'll compute the 8 occupation probabilities for one spin by inclusion:
    # P(n_a=x, n_b=y, n_c=z)
    sites=[left,i,right]
    # moments
    def mom(mask):
        ss=[sites[k] for k in range(3) if mask>>k & 1]
        if not ss:
            return 1.0
        return expect_product_n(G, ss)
    probs={}
    for occ in range(8):
        # probability = E prod (n if occ bit else 1-n)
        # expand
        total=0.0
        for mask in range(8):
            # mask selects which (1-n) factors? use inclusion
            pass
        probs[occ]=None
    # direct expansion
    out=np.zeros(8)
    for occ in range(8):
        val=0.0
        # product over sites of n or 1-n
        # expand as sum over subsets of the (1-n) choices where we replace 1-n by -n and add 1
        # For sites where occ bit is 0, factor (1-n); where 1, factor n.
        # Expand product.
        terms=[(1.0, [])]
        for k,site in enumerate(sites):
            new=[]
            want = (occ>>k)&1
            for coef, chosen in terms:
                if want:
                    new.append((coef, chosen+[site]))
                else:
                    new.append((coef, chosen))
                    new.append((-coef, chosen+[site]))
            terms=new
        for coef, chosen in terms:
            val += coef*mom_sites(G, chosen)
        out[occ]=val
    return out

def mom_sites(G, sites):
    if len(sites)==0:
        return 1.0
    # duplicate sites not expected
    return expect_product_n(G, sites)

def isolated_double_prob(G, i, neigh):
    # probability site i double and each neighbor single
    # spins independent
    # For one spin, site i occupied, and each neighbor has occupation? single means total occupation 1, which couples spins.
    # So cannot treat spins independently for "single".
    # Enumerate spin occupations of the involved sites.
    sites=[i]+neigh
    # one-spin occupation probabilities for these sites
    m=len(sites)
    # compute joint distribution of one spin occupations via expansion
    dist=np.zeros(1<<m)
    for occ in range(1<<m):
        terms=[(1.0, [])]
        for k,site in enumerate(sites):
            new=[]
            want=(occ>>k)&1
            for coef, chosen in terms:
                if want:
                    new.append((coef, chosen+[site]))
                else:
                    new.append((coef, chosen))
                    new.append((-coef, chosen+[site]))
            terms=new
        val=0.0
        for coef, chosen in terms:
            val += coef*mom_sites(G, chosen)
        dist[occ]=val
    # combine two spins
    prob=0.0
    for up in range(1<<m):
        for dn in range(1<<m):
            # site i double => up and dn occupied at i (index 0)
            if not ((up>>0)&1 and (dn>>0)&1):
                continue
            ok=True
            for k in range(1,m):
                total=((up>>k)&1)+((dn>>k)&1)
                if total!=1:
                    ok=False
            if ok:
                prob += dist[up]*dist[dn]
    return prob

def double_prob(G, i):
    n=G[i,i].real
    return n*n

for L,bc in [(6,'P'),(6,'O'),(8,'P'),(10,'P'),(10,'O'),(12,'P')]:
    if bc=='O':
        e,v=orbitals_open(L,L//2)
    else:
        e,v=orbitals_periodic(L,L//2)
    G=corr(v)
    iso=0.0
    D=0.0
    for i in range(L):
        neigh=[]
        if bc=='P':
            neigh=[(i-1)%L,(i+1)%L]
        else:
            if i>0: neigh.append(i-1)
            if i<L-1: neigh.append(i+1)
        iso += isolated_double_prob(G,i,neigh)
        D += double_prob(G,i)
    print(bc,L,'U=0 isoD',round(iso,6),'D',round(D,6),'iso/D',round(iso/D,6))
