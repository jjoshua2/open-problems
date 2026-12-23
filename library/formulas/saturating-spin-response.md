---
title: Fitted spin dependence of the amplitude cost at 50 electrons
origin: ours
source: 
models: HEG2D
status: checked
checked_how: arithmetic of the fit confirmed (81.1 and 1.50), then refitted with error bars: the saturation is not resolved (beta between -0.02 and 4.7 at one sigma) and a plain square or a linear law fits as well, by Claude, 2026-12-23
code: 
experiments: E-088, F-094, F-077, F-076, F-093
added: 2026-12-23, Claude
---

$$
A(\zeta)-A(0)=\frac{81.1\,\zeta^2}{1+1.5\,\zeta^2}\ \text{µHa per electron},\qquad \zeta=\frac{N_\uparrow-N_\downarrow}N
$$

**Symbols:** $A$ is the saving from doubling the outer amplitude at half motion. All checkpoint coefficients stay fixed and only the spin populations change.

**Fitted on:** two points, 37+13 and 45+5 electrons at $r_s=22$, with two parameters. It was then checked at 29+21 (E-088).

**How much to trust it: little.**
- The check could not fail in a useful way. Predicted +2.00, measured +1.77 with an error of about 4.9. No change at all, or twice the change, would also fit. It also used 80 of the 320 rows that were locked.
- With the four published values of $A$ and their errors, a free baseline gives chi-square 0.0 for this form, 1.1 for $c\,\zeta^2$ with $c=42$, 0.6 for $c\,|\zeta|$ with $c=33$, and 6.0 for $c\,\zeta^4$, each on 2 degrees of freedom. Only $\zeta^4$ looks disfavoured, as the direct test found (F-094).
- At 26 electrons the ratio grows with $\zeta$ (11 at 21+5, 24.5 at 25+1) where this form falls.
- A link with exchange or screening was suggested in the lock file. It was never derived.

**The other spin rule** in the notes, $M/I=-\frac18-\frac34\zeta^2$ and $A/I=-\frac58+\frac34\zeta^2$, passed at 45+5, $r_s=22$, and missed both terms by about 50 at 25+1, $r_s=14$ (F-077).

**What does hold:** the interaction $I$ hardly moves with spin, 51.7 to 55.6 at $r_s=22$.

**Source:** [spin-g-saturating/lock.md](https://github.com/jjoshua2/open-problems/blob/2a219a3529198a321fb6f8c30f25af5ebf4d320a/research-original/spin-g-saturating/lock.md), [spin-g-saturating/results.md](https://github.com/jjoshua2/open-problems/blob/2a219a3529198a321fb6f8c30f25af5ebf4d320a/research-original/spin-g-saturating/results.md), [spin-zeta4/results.md](https://github.com/jjoshua2/open-problems/blob/2a219a3529198a321fb6f8c30f25af5ebf4d320a/research-original/spin-zeta4/results.md). There is no fitting script in the repository.
