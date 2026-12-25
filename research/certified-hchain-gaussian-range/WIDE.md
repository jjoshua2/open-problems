# Wider interval arithmetic, experimental
Use numpy longdouble with >=63 significand fraction bits on the cloud executor,
not a float64 alias. For exact rational inputs, convert numerator and denominator
from decimal strings and bracket each by adjacent representables before quotient.
The tighter pi decimal bracket is justified by Machin's identity, bounding
arctan(1/5) with 32 terms and arctan(1/239) with 12 alternating terms.
All matrix interval endpoint arrays preserve longdouble and use corresponding
machine epsilon in roundoff bounds. scipy eigensolver merely proposes a binary64
congruence; all checks are done in longdouble. Must confirm successful
dense-system replay and independent results before any new registration.
