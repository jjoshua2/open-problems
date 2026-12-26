
"""Exact algebra toolkit for local entropy covers. Not a Hamiltonian/source verifier.
All energies physical/site, kB=J=1 unless caller converts explicitly.
Input rational numbers/integers only (not approximate floats).
"""
from fractions import Fraction as F
from collections import Counter,defaultdict
from itertools import combinations,product
from math import comb
Q=10**30
def f(x):
    assert not isinstance(x,float)
    return F(x)
def up(x,scale=Q):
    x=f(x);assert type(scale)is int and scale>0
    return F(-(-x.numerator*scale//x.denominator),scale)
def down(x,scale=Q):
    return -up(-f(x),scale)
def exp_interval(x):
    x=f(x)
    if x<0:
        l,h=exp_interval(-x);assert l>0
        return down(1/h),up(1/l)
    assert 0<=x<=12
    term=total=F(1)
    for k in range(1,100):
        term*=x/k;total+=term
    tail=term*x/100/(1-x/101)
    return down(total),up(total+tail)
def log_unit_hi(x):
    x=f(x);assert 1<=x<=2
    z=(x-1)/(x+1);p=z;s=F()
    for k in range(52):s+=p/(2*k+1);p*=z*z
    return up(2*(s+p/(105*(1-z*z))))
LOG2=log_unit_hi(2)
def log_hi(x):
    x=f(x);assert x>=1
    k=0
    while x>2:x/=2;k+=1
    return log_unit_hi(up(x))+k*LOG2
def partition_hi(spectrum,b):
    """Finite full spectrum list (exact energy, positive integer multiplicity).
    Spectrum validity/coverage belongs to caller."""
    b=f(b);assert b>=0 and spectrum and all(type(m)is int and m>0 for _,m in spectrum)
    E=[(f(e),m)for e,m in spectrum];emin=min(e for e,m in E)
    # positivity shift: exp(-b(E-Emin)), argument magnitude validated by exp_interval
    z=sum(m*exp_interval(-b*(e-emin))[1]for e,m in E)
    assert z>=1
    return log_hi(z)-b*emin
def addspin(js,S):
    return {J for j in js for J in [abs(j-S)+k for k in range(int(2*min(j,S))+1)]}
def conditional_reference(S,r,b,kappa):
    """Reference R=exp(-b S0·T_leaves); exact partial-trace upper affine in T_leaves².
    Valid all full local spin sectors and normalized states by relative entropy DPI."""
    S=f(S);b=f(b);kappa=f(kappa)
    assert S>0 and (2*S).denominator==1 and type(r)is int and r>=0 and b>=0
    js={F(0)}
    for _ in range(r):js=addspin(js,S)
    logs={}
    for j in sorted(js):
        terms=[]
        for J in sorted(addspin({j},S)):
            E=(J*(J+1)-S*(S+1)-j*(j+1))/2
            m=int(2*J+1);assert m>0
            terms.append(m*exp_interval(-b*E)[1])
        z=sum(terms)/(2*j+1);assert z>=1
        logs[j]=log_hi(z)
    intercept=max(v-kappa*j*(j+1)for j,v in logs.items())
    assert all(v<=intercept+kappa*j*(j+1)for j,v in logs.items())
    return dict(const=intercept+r*S*(S+1)*kappa,root=b,leaf=2*kappa,intercept=intercept,S=S,r=r,jlogs=logs)
def normdict(C):
    return {key:f(x)for key,x in C.items()if f(x)}
def add(C,D,a=1):
    a=f(a)
    for e,x in D.items():C[e]=C.get(e,F())+a*f(x)
    return C
def verify_reserve(residual,terms):
    """Exact reconstruction of residual operator coefficients.
    Each term=(scalar, literal operator-coefficient map, certified lower, certified upper).
    Bounds on a term's normalized expectation are caller's separately certified inputs.
    Multiple terms may overlap: their inequalities add, no independence assumption."""
    C={};upper=F()
    for scale,op,lo,hi in terms:
        scale,lo,hi=map(f,(scale,lo,hi));assert lo<=hi
        add(C,op,scale);upper+=scale*(hi if scale>=0 else lo)
    assert normdict(C)==normdict(residual)
    return upper
def fractional_cover(sites,patches,H,c,reserves=()):
    """All maps in total energy units. Each patch=(sites, rational fraction, certified logZ,
    beta times exact patch operator coefficient map). Each site MUST total 1.
    The operator maps use literal unordered bond identifiers, distinct physical sites.
    Returns s<=a+c e; exact residual reconstructed from separately qualified reserves."""
    sites=set(sites);n=len(sites);assert n>0
    seen=Counter();C={};A=F()
    for support,w,z,weighted in patches:
        support=set(support);w=f(w);assert support and support<=sites and w>=0
        assert all(len(e)==2 and len(set(e))==2 and set(e)<=support for e in weighted)
        for i in support:seen[i]+=w
        A+=w*f(z);add(C,weighted,w)
    assert dict(seen)=={i:F(1)for i in sites}
    assert all(len(e)==2 and len(set(e))==2 and set(e)<=sites for e in H)
    c=f(c);residual=add(C,H,-c)
    A+=verify_reserve(residual,reserves)
    return A/n,c
def conditional_cover(sites,contexts,H,c,reserves=(),order=None):
    """Literal finite weighted conditional cover. Each context=(root, earlier subset,
    weight, local ref[, global_order_dict]). Every realized order must have equal total
    context weight at every root; sum of those order weights 1. This checks that the
    entropy inequality is a mixture of legitimate full order chain rules, not just
    an inconsistent list of root conditionings. Analytic/combinatorial rank recipes
    are separate proof dependencies and should use weighted_line after verification."""
    sites=set(sites);n=len(sites);assert n>0;A=F();C={};seen=Counter();byorder=defaultdict(Counter)
    for ctx in contexts:
        root,leaf,w,ref=ctx[:4];localorder=ctx[4]if len(ctx)==5 else order
        w=f(w);L=set(leaf);assert root in sites and root not in L and len(L)==len(leaf) and L<=sites and w>=0
        assert ref["r"]==len(L)
        assert localorder is not None
        assert set(localorder)==sites and len(set(localorder.values()))==len(sites)
        assert all(localorder[x]<localorder[root]for x in L)
        key=tuple(sorted(sites,key=lambda x:localorder[x]))
        byorder[key][root]+=w
        seen[root]+=w;A+=w*f(ref["const"])
        for x in L:add(C,{frozenset((root,x)):ref["root"]},w)
        for x,y in combinations(L,2):add(C,{frozenset((x,y)):ref["leaf"]},w)
    assert dict(seen)=={i:F(1)for i in sites}
    for counts in byorder.values():assert set(counts)==sites and len(set(counts.values()))==1
    c=f(c);A+=verify_reserve(add(C,H,-c),reserves)
    return A/n,c
def weighted_line(rows):
    """Exact normalized convex mixture of independently qualified affine entropy lines."""
    assert rows and sum(f(w)for w,_ in rows)==1 and all(f(w)>=0 for w,_ in rows)
    return tuple(sum(f(w)*f(x[j])for w,x in rows)for j in (0,1))
def class_cut(U,alpha,line,scale=10**6):
    """Sufficient strict class exclusion, not actual critical temperature. F<=U, e>=alpha in class."""
    U,alpha=map(f,(U,alpha));a,c=map(f,line)
    assert U<alpha and a+c*alpha>0
    # if c>0 enforce strict positive slope as well; don't silently use beyond it.
    tmax=(alpha-U)/(a+c*alpha)
    if c>0 and tmax>=1/c:tmax=1/c
    T=down(tmax,scale)
    if U+T*(a+c*alpha)>=alpha or 1-c*T<=0:T-=F(1,scale)
    assert T>=0 and 1-c*T>0 and U+T*(a+c*alpha)<alpha
    return T
