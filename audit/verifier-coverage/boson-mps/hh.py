"""Hubbard-Holstein chain in TeNPy, one electron and one phonon tensor per site."""
import numpy as np, warnings, time
warnings.filterwarnings("ignore")
from tenpy.models.lattice import Lattice
from tenpy.models.model import CouplingMPOModel, CouplingModel, MPOModel
from tenpy.networks.site import SpinHalfFermionSite, BosonSite, set_common_charges
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg

def model(L, U, w, g, M, bc, anti=False):
    f, b = SpinHalfFermionSite("N", "Sz", filling=1.0), BosonSite(M, conserve=None)
    set_common_charges([f, b], "independent")
    fin = bc == "finite"
    lat = Lattice([L], [f, b], bc="open" if fin else "periodic", bc_MPS=bc)
    m = CouplingModel(lat)
    for s in "ud":
        m.add_coupling(-1.0, 0, f"Cd{s}", 0, f"C{s}", 1, plus_hc=True)
        if anti:
            m.add_coupling_term(1.0, 0, 2 * (L - 1), f"Cd{s} JW" if False else f"Cd{s}", f"C{s}", op_string="JW", plus_hc=True) if False else None
    m.add_onsite(U, 0, "NuNd"); m.add_onsite(w, 1, "N")
    m.add_coupling(g, 0, "Ntot", 1, "B", 0, plus_hc=True)
    return MPOModel(lat, m.calc_H_MPO())
