"""Specialize the existing Ewald cell and scalar correlation kernels. No parent banks."""

import subprocess
from pathlib import Path

import numpy as np


def source(n):
    d = 3 if n == 54 else 2
    box = Path("lattice/periodic.h").read_text().replace("#pragma once", "")
    head = {}
    exec(Path("response/build.py").read_text().split("exec(code,")[0], head)
    corr = head["head"]
    if n == 128:
        # Reuse precisely the production skew cell transformation.
        L = (
            np.array([[12, -8], [-2, 12]])
            @ np.array([[1, 0], [0.5, np.sqrt(0.75)]])
            * np.sqrt(2 * np.pi / np.sqrt(3))
        )
        a = Path("competition/largecell.py").read_text()
        env = dict(box=box, L=L, inv=np.linalg.inv(L))
        exec(
            "if True:\n"
            + a[a.index("    box=box.replace") : a.index("    for _ in range(2)")],
            env,
        )
        box = env["box"]
        for _ in range(2):
            i = corr.index("    if(tri){u[1]*=")
            j = corr.index("    double t=0;", i)
            corr = (
                corr[:i]
                + """    Box<D>::frac(u[0],u[1]);u[0]-=nearbyint(u[0]);u[1]-=nearbyint(u[1]);Box<D>::cart(u[0],u[1]);
"""
                + corr[j:]
            )
    f = Path("lattice/fermion.cpp").read_text()
    pair = f[
        f.index("    for(int i=0;i<n;i++)for(int j=0;j<i;j++){") : f.index(
            "    return z;\n }\n void chain"
        )
    ]
    pair = pair.replace("r/(D+s)", "r/(D+(p[104]?s:-1.))")
    tri = Path("competition/tri_fields.h").read_text()
    tri = tri[: tri.index("    double z=det")] + tri[tri.index("    double Z[6]") :]
    tri = (
        tri.replace("y[128];", "yy_unused[256];")
        .replace("[64]", "[128]")
        .replace("D1[128]", "D1[256]")
    )
    body = (
        Path("release/kernel.cpp")
        .read_text()
        .replace("// TRI", tri if d == 2 else "")
        .replace("// PAIR", pair)
    )
    return (
        box
        + corr
        + f"\nconstexpr int n={n},D={d},h=n*D,m=n/2,k=D==2?9:6,up=m;\n"
        + f[f.index("const double radius") : f.index("template<int D>struct Model")]
        + body
    )


if __name__ == "__main__":
    import sys

    for n in list(map(int, sys.argv[1:])) or [54, 64, 128]:
        subprocess.run(
            "/usr/bin/g++ -Irelease -std=c++17 -O3 -march=native -fopenmp -fno-math-errno -shared -fPIC -x c++ - -lopenblas -o".split()
            + [f"work/p{n}.so"],
            input=source(n),
            text=True,
            check=True,
        )
