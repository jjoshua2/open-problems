"""States whose energy is known: pyscf's Hartree-Fock determinant of an atom or molecule (basis cc-pvdz), or the plane-wave
determinant of a solid (closed form)."""
from qrec_verify import atoms, solids


def build(inst):
    model = solids.planewave_state(solids.solid_of(inst))[0] if inst["model"] == "Solid" else atoms.uhf_model(inst, "cc-pvdz")[0]
    return lambda params, x: model.apply({}, x)
