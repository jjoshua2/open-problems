"""check.py with another number of steps for L (entry steps_L, 14 if missing): the proof is the same, only L gets better.
usage: python3 more_steps.py FOLDER_WITH_A_COPY_OF_CHECK.PY STEPS NAME ..."""
import os, sys
folder, steps, names = sys.argv[1], int(sys.argv[2]), sys.argv[3:]; sys.path.insert(0, folder); os.chdir(folder)
import check
load = check.load
def patched(path): c = load(path); c["steps_L"] = steps; return c
check.load = patched; print(f"L after {steps} steps, kernel {os.environ.get('OPENBLAS_CORETYPE', 'default')}", flush=True)
for n in names: check.check(f"certificates/{n}.npz")
