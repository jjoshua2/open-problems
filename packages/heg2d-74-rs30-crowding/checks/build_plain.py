"""Compile the reference C++ code with the verifier's moves: a Gaussian step and plain Metropolis.

    python build_plain.py all|one      every electron moves (first measurement), or one electron (second)

Run after prepare.sh from $WORK/ref/research/heg-periodic-fields with the same PYTHONPATH as in that script.
"""
import runpy
import subprocess
import sys

run = subprocess.run
moves = sys.argv.pop(1)


def patched(cmd, *a, **k):
    s = k.get("input")
    if s and "square" in " ".join(cmd):
        i = s.index("bool rw=")
        j = s.index("for(int j=0;j<h;j++)", i)
        s = s[:i] + "bool rw=false;double s=step,drift=0;(void)rw;double Tg=T(g);\n " + s[j:]
        assert s.count("i%2?.14:1.") == 1
        if moves == "one":
            assert s.count("dx[j]=s*(noise(rng)") == 1
            s = s.replace("double Tg=T(g);\n ", "double Tg=T(g);int one=min(n-1,int(uni(rng)*n));\n ")
            s = s.replace("dx[j]=s*(noise(rng)", "dx[j]=s*(j/D==one)*(noise(rng)")
        k["input"] = s.replace("i%2?.14:1.", "1.")
        cmd = [c.replace("spinsector/widesquare.so", f"spinsector/plain_{moves}.so") for c in cmd]
    elif s:
        return None
    return run(cmd, *a, **k)


subprocess.run = patched
runpy.run_path("spinsector/build_wide.py", run_name="__main__")
