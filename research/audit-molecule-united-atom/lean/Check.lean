import UnitedAtom
/-! Prints what each main theorem says and every axiom it uses. -/
open UnitedAtom
#check @convex_transfer
#check @united_atom_identity
#check @molecule_floor
#check @admissible_of_smooth
#check @inv_dist_floor
#check @sector_step
#check @all_molecules
#print axioms convex_transfer
#print axioms united_atom_identity
#print axioms molecule_floor
#print axioms admissible_of_smooth
#print axioms inv_dist_floor
#print axioms sector_step
#print axioms Cert.sound
#print axioms all_checked
#print axioms all_molecules

/-! The check must refuse wrong data: a distance bound one unit too high, and a total one unit too high. -/
def good : Cert := certs0.head (by decide)
example : good.check = true := by decide +kernel
example : { good with ks := [[0, 321141650031], [0, 0]] }.check = false := by decide +kernel
example : { good with num := good.num + 1 }.check = false := by decide +kernel
