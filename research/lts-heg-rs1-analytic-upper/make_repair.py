from pathlib import Path
s=Path('upper.py').read_text()
# Choose a fixed analytic AMGM envelope on each existing 2-unit Gauss segment.
# Node-derived parameters merely choose among globally valid inequalities.
s=s.replace("    L3 = np.sqrt(np.maximum(h2 * h4, 0.0)) * UP\n    Hz = sum(ci * np.minimum(1.0, z * sqrt(2 * ai / E_NUM)) for ci, ai in zip(c, a)) * UP\n    K8 = 4 * Hz * Hz * K6 * UP",
"""    # Fixed tau per complete quadrature interval: analytic envelope, no sqrt/min function under rule.
    taus=[]; omegat=[]; mode=[]; Hcell=[]
    for i in range(m):
        sl=slice(i*nz,(i+1)*nz)
        tau=float(np.clip(sqrt(max(float(h4[sl]@Gz[1]),1e-30)/max(float(h2[sl]@Gz[1]),1e-30)),.01,4))
        tau=round(tau,6)
        t=float(np.clip(sqrt(max(float(K4[sl]@Gz[1]),1e-30)/2),.00001,4))
        t=round(t,7)
        v0=V[sl];v4=K4[sl]
        mode.append(int(np.sum((t+v4/t)/4)<np.sum(v0)))
        taus.append(tau);omegat.append(t)
        Hcell.append(sum(ci*min(1.,2*(i+1)*sqrt(2*ai/E_NUM)) for ci,ai in zip(c,a))*UP)
    tau=np.repeat(taus,nz);ot=np.repeat(omegat,nz);mde=np.repeat(mode,nz)
    L3 = (tau*h2+h4/tau)/2*UP
    Hz = np.repeat(Hcell,nz)
    K8 = 4 * Hz * Hz * K6 * UP""")
s=s.replace("    def x8(V, K4, K6, K8):\n        op = np.minimum(V, 0.5 * np.sqrt(K4))\n        return 105 * V ** 4 + 525 * V ** 2 * K4 + 251 * K4 ** 2 + 97 * V * K6 + 242 * op * K6 + 965 * op * op * K4 + 2 * K8",
"""    def x8(V, K4, K6, K8, op, op2):
        return 105 * V ** 4 + 525 * V ** 2 * K4 + 251 * K4 ** 2 + 97 * V * K6 + 242 * op * K6 + 965 * op2 * K4 + 2 * K8
    op=np.where(mde,(ot+K4/ot)/4,V)
    op2=np.where(mde,K4/4,V**2)
    # Both op and op2 separately dominate true min and its square pointwise.
    # Different choices of mode across intervals never used within an ellipse.""")
s=s.replace("    bL3 = (0.2 * H * H1 + H ** 3 * H1 / 0.2) / 2","    bL3 = max((t*H*H1 + H**3*H1/t)/2 for t in taus)\n    bop=max([bV]+[(t+b4/t)/4 for t in omegat]); bop2=max(bV**2,b4/4)")
s=s.replace("X8 = (W @ x8(V, K4, K6, K8)) * UP + ez(x8(bV, b4, b6, b8))","X8 = (W @ x8(V, K4, K6, K8, op,op2)) * UP + ez(x8(bV, b4, b6, b8,bop,bop2))")
s=s.replace("X8 += tail * x8(fV, f4, f6, f8)","om=min(fV,.5*sqrt(f4))*UP\n    X8 += tail * x8(fV, f4, f6, f8,om,om*om*UP)")
# Fine E3 cells are aligned with 2kF kink, exact previous upper rectangle law, same total Q.
s=s.replace("n, h = 2800, 2 * KF / 768","n, h = 5600, 2 * KF / 1536")
# Store diagnostic homogeneity pieces, not certificate for any other parameters.
s=s.replace("    E2 = (pos - neg) / (2 * pi ** 2)","    E2 = (pos - neg) / (2 * pi ** 2)\n    print('SCALE E2 pos,neg',pos/(2*pi*pi*N0), neg/(2*pi*pi*N0),flush=True)")
s=s.replace("    R3 = sqrt(phi2)","    print('ELLIPSE envelope errors',ez(x8(bV,b4,b6,b8,bop,bop2)),ez(cb(bL1,bV,bL3)), 'X6 X8',X6,X8,flush=True)\n    R3 = sqrt(phi2)")
assert s!=Path('upper.py').read_text()
Path('repaired.py').write_text(s)
