"""Specialize the existing cell for full polarization and faster singlet drifts."""

import subprocess
import sys

sys.path.insert(0, "release")
from build import source


def replace(s, a, b, n=1):
    assert s.count(a) == n, (a, s.count(a))
    return s.replace(a, b)


def build(n, polar):
    s = source(n)
    if polar:
        s = replace(s, "(i<m?0.:1.)-t", "1.", 2)
        s = replace(s, "(i/D<m?0.:1.)-t", "1.")
        s = replace(s, "s=(i<m)==(j<m)?1.:-1.,grad", "s=1.,grad")
        tag = "polar"
    else:
        s = replace(
            s, " double vecsign[m+3];", '#include "reduce.h"\n double vecsign[m+3];'
        )
        s = replace(
            s,
            "if(!integrate(order,grid",
            "if((full || !reduced(g,sg,z,cancel)) && !integrate(order,grid",
        )
        tag = "fast"
    subprocess.run(
        "/usr/bin/g++ -Irelease -Iday -std=c++17 -O3 -march=native -fopenmp -fno-math-errno -shared -fPIC -x c++ - -lopenblas -o".split()
        + [f"work/day/{tag}{n}.so"],
        input=s,
        text=True,
        check=True,
    )


if __name__ == "__main__":
    for n in [64, 128]:
        for polar in [False, True]:
            build(n, polar)
