"""Carry a state trained with ttrain.py --onebody to another cell: carry.py in.npz in.h.pkl out.npz lx ly [counts]. The orbitals are the ground state of the same
one-body Hamiltonian on the new cell; the tables are unchanged; pair factors and outer hopping come from meanfield.tables. Copies the h file to out.h.pkl."""
import pickle, shutil, sys, cbf, widen
st, _ = cbf.load(sys.argv[1]); par = pickle.load(open(sys.argv[2], "rb")); new = widen.widen(st, int(sys.argv[4]), int(sys.argv[5]), par, *sys.argv[6:7]); new.save(sys.argv[3], it=0)
shutil.copy(sys.argv[2], sys.argv[3].replace(".npz", ".h.pkl")); print("electrons", new.N, "filling", widen.filling(new).round(2))
