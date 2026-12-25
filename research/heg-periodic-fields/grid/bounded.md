# A bounded proposal for the translation integral

[Code](bounded.py) · [Earlier proposal](../day/sample2.py)

For a zero-momentum crystal, write $L=\psi(x-h/2)$, $M=\psi(x)$ and $R=\psi(x+h/2)$. Use normalized uniform measure for the shift h over a primitive cell on which the full signed state is periodic. Let $g(h)$ be a wrapped Gaussian density relative to this measure, with width $\sqrt{2/(Np_0)}$ for orbital precision $p_0$. The pinned chain samples $X\sim |\psi|^2$. Generate the joint center x and shift h with one of two draws.

* With probability $a=.65$, set $x=X$ and take h from g.
* Otherwise draw a uniform h and set one randomly chosen endpoint to X.

The common proposal denominator and energy ratio are

$$
 D=a g(h)M^2+(1-a)(L^2+R^2)/2,
 \quad w=LR/D,\quad E=\frac{\langle w(E_L^-+E_L^+)/2\rangle}{\langle w\rangle}.
$$

The product is real. The estimate retains its sign. Since $2|LR|\le L^2+R^2$, the absolute weight is at most $1/(1-a)=2.857143$. Relative weights can be larger because the denominator of the final ratio can be small. The bound is independent of N and holds even away from the Gaussian peak. Wrapped Gaussian images use seven copies per direction, as in the original implementation. Common translationally invariant Fourier factors cancel from the weight. Both endpoint derivatives still include them.

This couples proposal position and anchor. The earlier independent mixture put mass .03 on uniform shifts and .08 on endpoint anchors. Their joint mass was .0024. In 64/33 twist 11 the largest weight divided by the batch mean reached 1256. The new proposal cuts this to 42 on the same pinned configurations. Both estimates share the configurations and use different random shifts. The paired change deletes the same chain from both ratios. The alternative never changes the training or replaces the registered comparison.
