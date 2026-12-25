"""Hamiltonians as (kind, operator on a site, {class of bonds: operator}); energies in units of the hopping t.

Hubbard: H = - sum_<ij> (c'_i c_j + h.c.) - t2 sum_diagonal (c'_i c_j + h.c.) + U sum n_up n_down
t-J:     H = - sum_<ij> (c'_i c_j + h.c.) + J sum_<ij> (S_i.S_j - n_i n_j / 4) on sites that are not doubly occupied."""
import lattices
from paths import hopping, spin_spin, density_density, site_operator

NEAR, DIAGONAL = ((0, 0), (1, 0)), ((0, 0), (1, 1))


def add(*terms):
    return {q: sum(c * X[q] for c, X in terms) for q in terms[0][1]}


def hubbard(U, t2=0.):
    lat = lattices.square(1 if t2 else 0)
    bond = {lat.class_key(*NEAR): add((-1., hopping("hubbard")))}
    if t2: bond[lat.class_key(*DIAGONAL)] = add((-t2, hopping("hubbard")))
    return lat, ("hubbard", site_operator("hubbard", (0, 0, U)), bond)


def chain(U):
    """Hubbard chain."""
    lat = lattices.chain()
    return lat, ("hubbard", site_operator("hubbard", (0, 0, U)), {lat.class_key((0,), (1,)): add((-1., hopping("hubbard")))})


def tj(J):
    lat = lattices.square()
    return lat, ("tj", site_operator("tj", (0, 0, 0)), {lat.class_key(*NEAR): add((-1., hopping("tj")), (J, spin_spin("tj")), (-J / 4, density_density("tj")))})
