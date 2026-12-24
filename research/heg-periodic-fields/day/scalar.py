"""Compile only the log envelope and its derivatives, for amplitude columns."""

import subprocess
import sys

sys.path.insert(0, "release")
from build import source


def make(n, capped=False):
    s = source(n)
    i = s.index("    if(p[102]!=0)patch")
    j = s.index("    for(int i=0;i<n;i++)for(int j=0;j<i;j++){", i)
    s = s[:i] + s[j:]
    # The p[104] flag discriminates the two scalar channels here.
    s = s.replace("s=(i<m)==(j<m)?1.:-1.,grad", "s=1.,grad")
    suffix = "cap" if capped else ""
    if capped:
        from ceiling import patch
        s = patch(s, n)
    subprocess.run(
        "/usr/bin/g++ -Irelease -std=c++17 -O3 -march=native -fopenmp -fno-math-errno -shared -fPIC -x c++ - -lopenblas -o".split()
        + [f"work/day/scalar{suffix}{n}.so"],
        input=s,
        text=True,
        check=True,
    )


if __name__ == "__main__":
    for n in (64, 128):
        make(n)
