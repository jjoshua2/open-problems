"""One-site SU(2) sweeps to grow bond dimension with less memory. usage: onesite_grow.py IID OUT TAG D"""
import sys, os, time
iid, out, tag, D = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "hubbard_dmrg.py")).read()
sys.argv = ["dmrg.py", iid, out, "1", "col"]
exec(src.split("done = sorted(")[0])
ket = d.load_mps(tag=tag, nroots=1)
ket = d.copy_mps(ket, tag="ONESITE")
if ket.dot != 1:
    ket = d.adjust_mps(ket, dot=1)[0]
ns = [1e-5, 1e-5, 0, 0, 0, 0]
t = time.time()
e = d.dmrg(mpo, ket, n_sweeps=len(ns), bond_dims=[D]*len(ns), noises=ns, thrds=[1e-8]*len(ns), iprint=1, tol=1e-8)
_, dw, es = d.get_dmrg_results()
print(f"{iid} onesite D={D} E={e:.8f} E/N={e/n:.9f} dw={dw[-1]:.2e} sweeps={len(es)} {time.time()-t:.0f}s", flush=True)
d.copy_mps(ket, tag=f"O{D}")
open(f"{out}/O{D}.done", "w").write(str(e))
