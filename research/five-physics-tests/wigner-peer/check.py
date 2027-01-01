"""Exact rational checks for the explicit inequalities in README.md. Python >=3.8."""
from fractions import Fraction as Q


def require(condition):
    if not condition:
        raise ArithmeticError("failed bound")


def above(name, value, target):
    require(value > target)
    print(f"{name}: {float(value):.10f} > {float(target):.10f}")


def arctan_sum(n, terms):
    return sum(Q((-1) ** k, (2*k+1) * n ** (2*k+1)) for k in range(terms))


# Machin's identity. The tangent addition formula gives
# tan(4 atan(1/5))=120/119, tan(4 atan(1/5)-atan(1/239))=1.
pi_lo = 16 * arctan_sum(5, 8) - 4 * arctan_sum(239, 3)
pi_hi = 16 * arctan_sum(5, 9) - 4 * arctan_sum(239, 2)
require(Q('3.14159') < pi_lo < pi_hi < Q('3.14160'))
k_lo, k_hi = 2 / pi_hi, 2 / pi_lo
r_hi = Q('.399')
require(2*pi_lo*r_hi**2 > 1)
require(k_hi < Q('.637'))

# Original suggested far-disk check in physical units
require(Q('1.732')**2 < 3)
above('original large-disk margin',
      k_lo * (Q(3,4)*Q('1.732') - pi_hi/3) / r_hi, Q('0.4'))

# Rescaled estimates used in the tightened proof
target = Q(1, 600)
gate = Q('.01')
t = Q('1.005')
r = Q('.97')
require(1-r**2 > Q('.24')**2)
above('inner-radius saving', k_lo * Q('.24') * (1/r-1) / r_hi, target)
require(1-1/t**2 > Q('.099')**2)
above('near-pole contribution', k_lo * Q('.099') / (2*(2+t)), gate)

# Jensen on the sector and disk. The square-root upper bounds here are rational.
def sector(name, p, low, high, factor, root_upper):
    a, b, q, upper = map(Q, (low, high, p, root_upper))
    slope = Q('1.637')
    require(1 - slope*b > 0)
    mass = (b-a) - slope*(b**2-a**2)/2
    moment = (b**2-a**2)/2 - slope*(b**3-a**3)/3
    mean = q + moment/mass
    require(mean > 1 and upper**2 > mean**2-1)
    above(name, factor * mass / (pi_hi*upper*(1+mean)**2), gate)


require(1+Q('.101')**2 > t**2)
require(Q('1.2')-Q('.19') > t)
sector('half annulus', '1.2', '.101', '.6', 1, '1.079')
sector('whole disk', '1.6', '0', '.19', 2, '1.362')

# Cauchy kernel comparison after averaging over disk radii.
a, b = Q('1.5'), Q('1.6')
angle = Q('.842')
require(1-angle**2/2+angle**4/24 < 1/a)
require(Q('1.118')**2 < a*a-1)
require(b/(b-a) == 4**2)
ratio = (1 + (1-r)/(a-1))**2 * 2*b*4
above('large-disk transfer', k_lo*(Q('.99')*Q('1.118')-angle)/ratio, gate)

# Convert from F = R u to u.
require(t*t - 1 > Q('.1')**2)
above('outer-radius saving', (gate - k_hi*(t-1))*Q('.1')/r_hi, target)

# Repaired centers have disjoint disks of radius .9 times d_triangle.
cos_lo = 1 - (11*pi_hi/60)**2/2
packing_new = (1 + Q(22,9))**2
packing_old = (1 + Q(22,9)/cos_lo)**2
require(packing_new < 12 and packing_old < 16)
print(f'packing upper bounds: {float(packing_new):.8f}, {float(packing_old):.8f}')

# Independent compactly supported localized trial (scaled Hartree units).
# Sum 6m / ((sqrt(3)/2) m)^3 over triangular shells.
require(Q('1.732')**2 < 3)
s_upper = pi_hi**2 * (2 / Q('1.732'))**3
require(s_upper < 16)
require(Q('1.772')**2 < pi_lo)
trial_upper = 12/Q('1.772') + Q(1,16)*s_upper/Q('.8')**3
require(trial_upper < 9)
print(f'trial coefficient upper bound: {float(trial_upper):.8f}')
print('all comparisons passed using rational arithmetic')
