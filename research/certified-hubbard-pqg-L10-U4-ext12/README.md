# L10 half-filled U4 ext12 continuation

Actual QMBL Hubbard/square_100_P_50_4, nearest-neighbor unshifted Hubbard at t=1, U=4, 10×10 periodic square torus 100 sites and 200 undirected bonds, Nup=Ndown=50. No PH constraints. Same exact phase checker (byte-identical to previously verified L10 ext12) and source dependency ../lts_hubbard_comp346726/run.py SHA256 81c854a1a2b8366886e8fab9fdfb29741f6e51c2f0d99dc7654ac549b664ee12, original enumeration and numerical solver credited to detochenko #346726, Apache-2.0. Exact proof logic and phase controls described in ../lts_hubbard_ext36_L10/README.md and previous ext12 U2/doped packages. Registry checked live 64763394841865d1cabcd353e38e752e5e7ab99d, strongest prior U4 lower −0.919494/site, reference stochastic AFQMC −0.8612±0.0004/site.

## Continuation method

Previous 300-step U4 ext12 stopped before saving primal and did not beat current exact lower; frozen candidate −0.9439169439 was numerical only. This continuation projects its actual same-sector dual, initializes global primal from same-coupling minimal U4 state and local primal from same-geometry U2 ext12 state. These numerical seeds need not be feasible for U4; objective, equality coefficients and exact proof reconstructed. 500+500 ADMM updates, save full primal+dual before repair. Tested dual repair at steps 0,3,6,10,15,22,32,48,64,96. At500 best −0.9210688769 missed current incumbent, more repair past32 worsened. At1000 best −0.9047647256630393 improved numerically, primal approximate −0.8920918360. Repair stop32 again best; 48/64/96 worsened, robust negative screen. Numerical solve 361.98s, max RSS1975844KiB, all candidates and states saved. Exact candidate verification required independently.

## Reproduction

    cd lts_hubbard_L10_U4_ext12_continue
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python solve_continue.py 4
    python exact_finite.py 10 4 50 ext12 ext12_U4_1000.npz U4_replay.json

Regenerate from previous half-filled minimal U4 global state, U2 ext12 local state and negative U4 ext12 saved candidate. Saved-witness exact replay needs only checker, witness and original transparent enumeration source; it does not rely on any numerical initializer. The first exact replay hit wall timeout230s (exit124; enumeration105.3s, no completed proof JSON). Original timeout preserved. A second bounded exact replay was started on the identical witness, without any optimizer restart. No external submission or registry edit.
