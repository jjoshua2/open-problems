import numpy as np, sys, time
from tjvmc import *
from opt import *
base = sys.argv[1]   # param file of base state (no LS)
c1 = float(sys.argv[2]); ld = float(sys.argv[3]); seed = int(sys.argv[4]); tag = sys.argv[5]
nmeas = int(sys.argv[6])
# read header
import struct
h = struct.unpack("8i", open(base, "rb").read(32))
N, nu, nd, mode, nb = h[:5]
raw = open(base, "rb").read()
off = 32 + 8 * nb
JJ, C1, C2, ES, LD, _ = struct.unpack("6d", raw[off:off+48])
off += 48
def rd(n):
    global off
    a = np.frombuffer(raw, dtype="<f8", count=n, offset=off).copy(); off += 8 * n; return a
OU = rd(N*nu).reshape(N, nu); OD = rd(N*nd).reshape(N, nd); F = rd(N*N).reshape(N, N)
VHH = rd(N*N).reshape(N, N); VSS = rd(N*N).reshape(N, N); VHS = rd(N*N).reshape(N, N)
bonds = []
bb = struct.unpack(f"{2*nb}i", raw[32:32+8*nb])
for k in range(nb): bonds.append((bb[2*k], bb[2*k+1]))
setup_nbr(N, bonds); sample.N = N; sample.NU = nu; sample.ND = nd
# mean energy of base
init(base)
S0 = sample(64, 40, 30, 1, seed)
E0 = np.array([eloc(s) for s in S0]); m = E0.mean()
print(tag, "base E", m, "+-", E0.std()/np.sqrt(len(E0)/4), flush=True)
p = f"runs/{tag}_ls.bin"
write_params(p, N, nu, nd, mode, bonds, c1=c1, c2=0.0, eshift=m, ldamp=ld, OU=OU, OD=OD, F=F, VHH=VHH, VSS=VSS, VHS=VHS)
init(p)
t = time.time()
S = sample(32, 30, nmeas, 1, seed + 5)
EL = np.array([eloc(s) for s in S])
np.savetxt(f"runs/{tag}_ls_s{seed}.txt", EL)
n = len(EL)
b = EL.reshape(-1, 32).mean(1)
err = b.std(ddof=1) / np.sqrt(len(b)) * 1.5
srt = np.sort(np.abs(EL - np.median(EL)))[::-1]; k = int(np.sqrt(n))
hill = k / np.sum(np.log(srt[:k] / srt[k]))
print(tag, f"LS c1 {c1} ld {ld} seed {seed}: n {n} E {EL.mean():.5f} +- {err:.5f} per site {EL.mean()/N:.6f} hill {hill:.2f} t {time.time()-t:.0f}s", flush=True)
