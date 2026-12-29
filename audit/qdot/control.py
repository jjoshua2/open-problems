"""Two opposite spins at omega=1. The cusp is exact, the Gaussian width is deliberately off."""
def build(inst):
    import jax.numpy as jnp
    if inst["model"] != "QDot2D" or inst["params"] != {"omega": 1, "N_up": 1, "N_dn": 1}:
        raise ValueError("only the two-electron unit trap")
    def apply(params, x):
        r = jnp.linalg.norm(x[:, :2]-x[:, 2:], axis=1)
        return jnp.log1p(r) - 0.5*params["alpha"]*jnp.sum(x*x, axis=1)
    return apply


if __name__ == "__main__":
    from math import gamma
    a = 0.94
    # Relative radius moments of r exp(-a r^2/2), before multiplying by (1+r)^2.
    def m(k):
        return 0.5 * (2/a)**(1+k/2) * gamma(1+k/2)
    z = m(0) + 2*m(1) + m(2)
    mean_r2 = (m(2) + 2*m(3) + m(4))/z
    print(2*a+1 + (a-1)*(m(1)+m(2))/z + 0.5*(1-a*a)*(1/a+mean_r2/2))
