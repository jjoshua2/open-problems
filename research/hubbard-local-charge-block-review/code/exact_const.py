from decimal import Decimal, getcontext
from fractions import Fraction
getcontext().prec = 80

def sqrt_dec(x):
    return Decimal(x).sqrt()

pi = Decimal('3.141592653589793238462643383279502884197169399375105820974944592307816406286209')
# pi bounds from known digits, use conservative bracket
pi_lo = Decimal('3.1415926535897932384626433832795028841971')
pi_hi = Decimal('3.1415926535897932384626433832795028841972')

# c(U) <= 1 for U>=0: c(0)=1, decreasing.
print('c(0)', (sqrt_dec(16))/4)

# gap inequality: c - c^2/64 - c/sqrt(2) > 0 for 0<c<=1
# equivalent to 1 - c/64 - 1/sqrt(2) > 0
s2 = sqrt_dec(2)
lhs = 1 - Decimal(1)/64 - 1/s2
print('min margin factor', lhs, 'positive', lhs>0)

# U=4 constant
c4 = sqrt_dec(2) - 1
val_lo = pi_lo * c4 / 4
val_hi = pi_hi * c4 / 4
print('pi(sqrt2-1)/4 interval', val_lo, val_hi)
print('claimed > 0.32532', val_lo > Decimal('0.32532'))

bulk_lo = 1 - pi_hi/4
bulk_hi = 1 - pi_lo/4
print('1-pi/4 interval', bulk_lo, bulk_hi)

# rational comparison of dimer formula
# c=(sqrt(U^2+16)-U)/4
# at U=4, sqrt(32)-4 all over 4 = sqrt(2)-1
print('sqrt32', sqrt_dec(32), '4*sqrt2', 4*s2)
