"""The author's check.py from a copy of his folder, keeping its L for refeval.py and the other programs.  OPENBLAS_CORETYPE=Sandybridge or Haswell gives the kernels of other processors.
usage: python3 rerun_check.py /tmp/ef_ref/copy/entropy-fermions /tmp/ef_ref/L NAME ..."""
import os, sys
folder, keep, names = sys.argv[1], os.path.abspath(sys.argv[2]), sys.argv[3:]; os.makedirs(keep, exist_ok=True); sys.path.insert(0, folder); os.chdir(folder)
import check
print("kernel", os.environ.get("OPENBLAS_CORETYPE", "default"), flush=True)
for n in names: check.check(f"certificates/{n}.npz", keep=f"{keep}/{n}_L.npz")
