"""Check exact interval arithmetic and a half-line Jacobi positivity test."""
from fractions import Fraction as F

# Sourced from the two pinned registry records identified in README.md.
bounds = {
    '0.5': ('-.699219772368', '-.699119772367', '-.7484438635', '-.7174376099'),
    '1.5': ('-1.336327045060', '-1.336327045059', '-1.466', '-1.390043092'),
    '2': ('-2.123048302726', '-2.123048302725', '-2.1840572', '-2.140975128'),
}

def fmt(x):
    n = x * 10**12
    assert n.denominator == 1
    a, b = divmod(abs(n.numerator), 10**12)
    return ('-' if x < 0 else '') + str(a) + '.' + str(b).zfill(12)

cost = {}
for g, row in bounds.items():
    sl, su, el, eu = map(F, row)
    assert el <= eu < sl <= su
    cost[g] = (sl - eu, su - el)
    print(g, 'cost', *map(fmt, cost[g]))
diff = cost['1.5'][0] - cost['0.5'][1]
gate = F(bounds['1.5'][0]) - cost['2'][1]
print('minimum increase', fmt(diff))
print('strict upper-energy gate at 1.5 for comparison with 2', fmt(gate))
assert diff >= F('.00439195') and F('-1.397336') < gate
a = F('.05050763')  # upper bound on 1/(14 sqrt(2))
assert a*a*392 > 1 and a+a*a/(4-2*a) < F('.051162')

def check_dimer(g, delta, cut=64):
    """LDL on levels 0,...,cut-1 plus an analytic bound from cut upwards."""
    x = g*g / 2
    # (b^dagger + sqrt(x)) (b + sqrt(x)) / 2 >= N/4 - x/2
    tail = F(cut, 4) - x/2 - 1 + delta
    assert tail > 0
    for sign in (-1, 1):
        correction = (cut*x/4) / tail
        for n in reversed(range(cut)):
            pivot = (n+x)/2 + sign*(-1)**n + delta - correction
            assert pivot > 0, (g, sign, n)
            correction = (n*x/4) / pivot

def trial_saving(g):
    # 1 / (2 (1 + sqrt(1-2/g^4))^2) <= 13/100 for g >= 2.8
    assert g >= F("2.8") and 1-2/g**4 >= F(49,50)**2
    assert 1/(2*(1+F(49,50))**2) < F(13,100)
    return 1/(2*g*g) - F(13,100)/g**6

# Cover adjacent closed intervals. Right endpoint supplies the decreasing
# trial saving. For the infinite interval drop the saving entirely.
points = list(map(F, '3.22 3.221 3.223 3.227 3.235 3.25 3.28 3.34 3.46 3.7 4.1 4.4'.split()))
target = F('.053700')
for j, left in enumerate(points):
    right = points[j+1] if j+1 < len(points) else None
    check_dimer(left, target + (trial_saving(right) if right else 0))
print('D(g) <=', fmt(target), 'for g >= 3.22, intervals', len(points))
assert target < cost['1.5'][0]

# Stronger 1.5 lower endpoint from independent.py. The subsequent comparisons
# use this trial or its long-block extension.
points = list(map(F, '2.8 2.801 2.804 2.81 2.825 2.86 2.93 3.07 3.35 3.8'.split()))
target = F('.074700')
for j, left in enumerate(points):
    right = points[j+1] if j+1 < len(points) else None
    check_dimer(left, target + (trial_saving(right) if right else 0))
print('D(g) <=', fmt(target), 'for g >= 2.8, intervals', len(points))
assert target < F('.074738441027')

# Concavity in q = g^2. Use a fixed scalar y per subinterval.
g_star, delta = F('3.058'), F('.113682268')
check_dimer(g_star,delta)
def difference(q,p):
    # p is the q midpoint. y=p^2-2. The binomial expansion is in
    # 2 cos(2k)/p^2. Following the degree-four term, bound every omitted
    # coefficient by one and drop the mean-zero odd fifth term.
    z = 2/p**2
    root_lower = p*(1-1/(4*p**4)-F(15,64)/p**8-z**6/(1-z))
    sep_shift = q/4+(p**2-2)/(4*q)-root_lower/2
    chord = -F('.1840572')+(F('.1840572')-delta)*(q-4)/(g_star**2-4)
    return sep_shift-chord

peak_cap = F('.075030')
worst = F(0)
for j in range(400,784):
    mid = F(2*j+1,200)
    for q in [F(j,100),F(j+1,100)]:
        worst = max(worst,difference(q,mid))
assert worst < peak_cap < F('.075033661091')
print('D(g) <',fmt(peak_cap),'throughout [2,2.8], 384 intervals')

# Small g. Use the separable free Fermi sea with uniform displacement,
# e_sep(q) <= -.636619 - q/4. The pi inequality is checked by Machin.
def atan_bound(k,n):
    return sum(F((-1)**i, (2*i+1)*k**(2*i+1)) for i in range(n))
pi_hi = 16*atan_bound(5,7)-4*atan_bound(239,2)
assert F('.636619')*pi_hi < 2
for q in [F('.25'),F('.69')**2]:
    e_lower = -F('.7484438635')-(F('1.466')-F('.7484438635'))*(q-F('.25'))/2
    assert -F('.636619')-q/4-e_lower < peak_cap
assert F('.25')/4 < peak_cap
print('D(g) <',fmt(peak_cap),'throughout [0,.69]')

# Close the interval between 1.94 and 2 using the preceding physical chord.
# sqrt(1-2/q^2) >= .92 gives 1/(2(1+sqrt)^2) <= .136.
q0 = F('1.94')**2
assert 1-2/q0**2 > F('.92')**2 and 1/(2*F('1.92')**2) < F('.136')
slope = (F('2.1840572')-F('1.466'))/F('1.75')
assert -F('.5')+1/(2*q0*q0)+slope < 0
assert -q0/2-1/(2*q0)+F('.136')/q0**3+F('1.466')+slope*(q0-F('2.25')) < peak_cap
print('D(g) <',fmt(peak_cap),'throughout [1.94,2]')

# Exhaust the high/low patterns used in ASYMPTOTICS.md, section 2b.
# Sites 3 and 4 are the endpoints, 2 through 5 the four-site window.
from itertools import product

def good(bits):
    def isolated(k):
        return bits[k-1:k+3] == (0,1,1,0)
    return any(bits[2:6]) and all(
        not bits[k] or isolated(k-1) or isolated(k) for k in range(2,6))

survivors = 0
for before in product((0,1),repeat=8):
    if not good(before):
        continue
    for new in product((0,1),repeat=2):
        after = before[:3] + new + before[5:]
        if good(after) and all(before[k] or after[k] for k in (3,4)):
            assert before[2:6] == after[2:6] == (0,1,1,0)
            survivors += 1
assert survivors == 16
