"""Build the spin-polarized Gamma kernel and scalar libraries from the HEG root.

Adapted from day/compile2.py and day/scalar.py. These specializations apply
to the source text returned by release/build.py, leaving parent kernels intact.
"""
from pathlib import Path
import subprocess
import sys
import tempfile

sys.path.insert(0, "release")
from build import source as release_source

OUT = Path("work/gamma91")


def replace(s, old, new, count=1):
    if s.count(old) != count:
        raise ValueError((old, count, s.count(old)))
    return s.replace(old, new)


def source91():
    s = release_source(91)
    # Odd spin-polarized determinant. m=floor(n/2) has no physical meaning here.
    # Box<D>::n is a data member, so specialize all matrix bounds literally.
    s = replace(s, "up=m;", "up=n;")
    s = replace(s, "[m*2]", "[91]", 10)
    s = replace(s, "[2*m]", "[91]", 2)
    s = replace(s, "work[128*m]", "work[64*91]")
    s = replace(s, "C H[64][D][21]", "C H[91][D][21]")
    s = replace(s, "(i<m?0.:1.)-t", "1.", 2)
    s = replace(s, "(i/D<m?0.:1.)-t", "1.")
    s = replace(s, "s=(i<m)==(j<m)?1.:-1.,grad", "s=1.,grad")
    # Both the dipole gate and its augmented copy in response/build.py.
    s = replace(s, "if(n<2 || n>128 || n%2)", "if(n!=91)", 2)
    s = replace(s, "s=((i<n/2)==(j<n/2))?1.:-1.,b", "s=1.,b", 2)
    # A periodic Gaussian has no minus sign under either supercell wrap.
    # Preserve the release/kernel.cpp quintic taper and nearest-image branch.
    i = s.index("       if(D==2){\n          double dx=y[i*D]")
    j = s.index("       if(w>.64){", i)
    if s[i:j].count("p[101]") != 1:
        raise ValueError("Unexpected twist code")
    s = s[:i] + s[j:]
    if "p[101]" in s or "n%2" in s or "m*2]" in s:
        raise ValueError("Unexpected residual twist or even-size dependence")
    return s


def scalar(s):
    # Same derivative shortcut as day/scalar.py. Keep the mixed three-body
    # amplitude in tri_fields.h and skip the Slater part of the evaluation.
    start = s.index("    if(p[102]!=0)patch")
    end = s.index("    for(int i=0;i<n;i++)for(int j=0;j<i;j++){", start)
    return s[:start]+s[end:]


def compile_one(name, body):
    # Replace the destination inode only after successful linking.
    with tempfile.TemporaryDirectory(dir=OUT) as tmp:
        path = Path(tmp, name+".so")
        cmd = ["/usr/bin/g++", "-Irelease", "-Iday", "-std=c++17", "-O3",
               "-march=native", "-fopenmp", "-fno-math-errno", "-shared",
               "-fPIC", "-x", "c++", "-", "-lopenblas", "-o", str(path)]
        subprocess.run(cmd, input=body, text=True, check=True)
        path.replace(OUT/path.name)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    s = source91()
    compile_one("polar91", s)
    compile_one("scalar91", scalar(s))
    compile_one("density", Path("day/fourier.cpp").read_text())
