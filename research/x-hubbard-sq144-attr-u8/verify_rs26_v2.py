import json, sys
import numpy as np
from qrec_verify import hamiltonians as qham

LX, LY, NS, NE = 12, 12, 144, 63
N_BAR = 2.0 * NE / NS

dmap = np.zeros((7, 7), dtype=int)
idx = 0
for dx in range(7):
    for dy in range(dx + 1):
        dmap[dx, dy] = idx
        idx += 1

dist_id = np.zeros((NS, NS), dtype=int)
nbr = np.zeros((NS, 4), dtype=int)
nnn = np.zeros((NS, 4), dtype=int)
for i in range(NS):
    x, y = divmod(i, LY)
    nbr[i] = [((x+1)%LX)*LY+y, ((x-1)%LX)*LY+y, x*LY+(y+1)%LY, x*LY+(y-1)%LY]
    nnn[i] = [((x+1)%LX)*LY+(y+1)%LY, ((x+1)%LX)*LY+(y-1)%LY, ((x-1)%LX)*LY+(y+1)%LY, ((x-1)%LX)*LY+(y-1)%LY]
    for j in range(NS):
        x2, y2 = divmod(j, LY)
        dx = min(abs(x - x2), LX - abs(x - x2))
        dy = min(abs(y - y2), LY - abs(y - y2))
        if dy > dx: dx, dy = dy, dx
        dist_id[i, j] = dmap[dx, dy]

def load_params(path):
    vals = np.loadtxt(path)
    p = 0
    f_pair = np.zeros(28); f_pair[0] = 1.0; f_pair[1:] = vals[p:p+27]; p += 27
    g_gutz = vals[p]; p += 1
    v_n = np.zeros(28); v_n[1:] = vals[p:p+27]; p += 27
    v_s = np.zeros(28); v_s[1:] = vals[p:p+27]; p += 27
    v_p = np.zeros(28); v_p[1:] = vals[p:p+27]; p += 27
    v_c = np.zeros(28); v_c[1:] = vals[p:p+27]; p += 27
    c3 = vals[p:p+18]
    return f_pair, g_gutz, v_n, v_s, v_p, v_c, c3

def eval_psi0_batch(cfgs, params):
    f_pair, g_gutz, v_n, v_s, v_p, v_c, c3 = params
    B = cfgs.shape[0]
    dn = cfgs[:, :NS]
    up = cfgs[:, NS:]
    F_mat = f_pair[dist_id]
    Vn, Vs, Vp, Vc = v_n[dist_id], v_s[dist_id], v_p[dist_id], v_c[dist_id]

    logabs = np.empty(B, dtype=np.float64)
    signs = np.empty(B, dtype=np.int8)
    for b in range(B):
        s, la = np.linalg.slogdet(F_mat[np.ix_(np.flatnonzero(up[b]), np.flatnonzero(dn[b]))])
        logabs[b] = la
        signs[b] = int(np.sign(s))

    d = (up * dn).astype(np.float64)
    h = ((1 - up) * (1 - dn)).astype(np.float64)
    p = (up != dn).astype(np.float64)
    sv = (up - dn).astype(np.float64)
    nv = (up + dn).astype(np.float64) - N_BAR

    D1 = d[:, nbr].sum(axis=2)
    H1 = h[:, nbr].sum(axis=2)
    P1 = p[:, nbr].sum(axis=2)
    S1 = sv[:, nbr].sum(axis=2)
    D2 = d[:, nnn].sum(axis=2)
    H2 = h[:, nnn].sum(axis=2)

    j3 = (
        c3[0] * (d * H1**2).sum(axis=1)
        + c3[1] * (h * D1**2).sum(axis=1)
        + c3[2] * (d * H1**3).sum(axis=1)
        + c3[3] * (h * D1**3).sum(axis=1)
        + c3[4] * (d * D1**2).sum(axis=1)
        + c3[5] * (h * H1**2).sum(axis=1)
        + c3[6] * (p * D1**2).sum(axis=1)
        + c3[7] * (p * H1**2).sum(axis=1)
        + c3[8] * (p * D1 * H1).sum(axis=1)
        + c3[9] * (d * P1**2).sum(axis=1)
        + c3[10] * (h * P1**2).sum(axis=1)
        + c3[11] * (d * H1 * P1).sum(axis=1)
        + c3[12] * (h * D1 * P1).sum(axis=1)
        + c3[13] * (p * P1**2).sum(axis=1)
        + c3[14] * (p * sv * S1 * D1).sum(axis=1)
        + c3[15] * (p * sv * S1 * H1).sum(axis=1)
        + c3[16] * (d * H2**2).sum(axis=1)
        + c3[17] * (h * D2**2).sum(axis=1)
    )

    J = (g_gutz * d.sum(axis=1)
         + 0.5 * np.einsum('bi,ij,bj->b', nv, Vn, nv)
         + 0.5 * np.einsum('bi,ij,bj->b', sv, Vs, sv)
         + 0.5 * np.einsum('bi,ij,bj->b', p, Vp, p)
         + np.einsum('bi,ij,bj->b', nv, Vc, p)
         + j3)
    return logabs + J, signs

def eval_factor(e0, alpha, eshift, cap, ftype):
    de = e0 - eshift
    if ftype == 0: return 1.0 + alpha * de
    return np.exp(alpha * cap * np.tanh(de / cap))

def main():
    param_path, dump_path = sys.argv[1], sys.argv[2]
    ftype = int(sys.argv[3]); alpha = float(sys.argv[4]); eshift = float(sys.argv[5]); cap = float(sys.argv[6])
    inst = json.load(open("instance.json"))
    H = qham.build(inst).hamiltonian
    params = load_params(param_path)

    cfgs, cpp_log0, cpp_s0, cpp_e0, cpp_e1 = [], [], [], [], []
    with open(dump_path) as fh:
        for line in fh:
            parts = line.strip().split()
            cfgs.append([int(c) for c in parts[0]] + [int(c) for c in parts[1]])
            cpp_log0.append(float(parts[2])); cpp_s0.append(int(parts[3])); cpp_e0.append(float(parts[4]))
            cpp_e1.append(float(parts[7]))
    cfgs = np.array(cfgs, dtype=np.int8)
    n_cfg = len(cfgs)

    py_log0, py_s0 = eval_psi0_batch(cfgs, params)
    max_log0_err = float(np.max(np.abs(py_log0 - np.array(cpp_log0))))
    sign0_ok = int(np.sum(py_s0 == np.array(cpp_s0)))

    conns, mels = H.get_conn_padded(cfgs)
    conns, mels = np.asarray(conns), np.asarray(mels)
    max_e0_err = 0.0
    e0_list = []
    for i in range(n_cfg):
        nz = np.abs(mels[i]) > 1e-13
        lp, sp = eval_psi0_batch(conns[i, nz], params)
        e0_rs26 = float(np.sum(mels[i, nz] * (sp * py_s0[i]) * np.exp(lp - py_log0[i])))
        e0_list.append(e0_rs26)
        max_e0_err = max(max_e0_err, abs(e0_rs26 - cpp_e0[i]))

    # Check exact Lanczos E1 on cfg 0
    nz0 = np.abs(mels[0]) > 1e-13
    c0_nz, m0_nz = conns[0, nz0], mels[0, nz0]
    lp0, sp0 = eval_psi0_batch(c0_nz, params)
    c2_all, m2_all = H.get_conn_padded(c0_nz)
    c2_all, m2_all = np.asarray(c2_all), np.asarray(m2_all)
    f0 = eval_factor(e0_list[0], alpha, eshift, cap, ftype)
    e1_rs26 = 0.0
    for j in range(len(c0_nz)):
        nz2 = np.abs(m2_all[j]) > 1e-13
        lpp, spp = eval_psi0_batch(c2_all[j, nz2], params)
        e0_p = float(np.sum(m2_all[j, nz2] * (spp * sp0[j]) * np.exp(lpp - lp0[j])))
        fp = eval_factor(e0_p, alpha, eshift, cap, ftype)
        e1_rs26 += float(m0_nz[j]) * (sp0[j] * py_s0[0]) * np.exp(lp0[j] - py_log0[0]) * (fp / f0)
    e1_err = abs(e1_rs26 - cpp_e1[0])

    print(f"V2 rs26 check (ftype={ftype}, {n_cfg} cfgs): sign={sign0_ok}/{n_cfg} max|dlog0|={max_log0_err:.3e} max|dE0|={max_e0_err:.3e} |dE1[0]|={e1_err:.3e}")
    assert sign0_ok == n_cfg and max_log0_err < 1e-11 and max_e0_err < 1e-10 and e1_err < 1e-10

if __name__ == "__main__":
    main()
