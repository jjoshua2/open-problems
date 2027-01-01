import itertools
lab={0:'.',1:'u',2:'d',3:'X'}
def sign_even(o):
    return 1 if o==3 else -1
def sign_odd(o):
    return -1 if o==0 else 1
def Dloc(o):
    return 1 if o==3 else 0

# hop spin bit between two sites
# enumerate occupations
rows=[]
for parity_first in (0,1):
    # site i parity
    pass

def local_sign(o, parity):
    return sign_even(o) if parity==0 else sign_odd(o)

results=set()
for bit in (1,2):
    for a,b in itertools.product(range(4), repeat=2):
        # move bit from a to b if a has bit and b lacks bit
        if (a & bit) and not (b & bit):
            a2=a ^ bit
            b2=b | bit
            pres = (Dloc(a)+Dloc(b))==(Dloc(a2)+Dloc(b2))
            for par_a in (0,1):
                par_b=1-par_a
                before=local_sign(a,par_a)*local_sign(b,par_b)
                after=local_sign(a2,par_a)*local_sign(b2,par_b)
                rel=before*after  # phase_before/phase_after? product of signs changes by rel
                results.add((par_a, lab[a]+lab[b], lab[a2]+lab[b2], 'pres' if pres else 'change', rel))
for row in sorted(results):
    print(row)
