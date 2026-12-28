import json
import sys
import numpy as np
from qrec_verify import hamiltonians as qham

LX, LY = 12, 12
NS = 144
NE = 63
N_BAR = 2.0 * NE / NS

dmap = np.zeros((7, 7), dtype=int)
idx = 0
for dx in range(7):
    for dy in range(dx + 1):
        dmap[dx, dy] = idx
        idx += 1

dist_id = np.zeros((NS, NS), dtype=int)
for i in range(NS):
    x1, y1 = divmod(i, LY)
    for j in range(NS):
        x2, y2 = divmod(j, LY)
        dx = min(abs(x1 - x2), LX - abs(x1 - x2))
        dy = min(abs(y1 - y2), LY - abs(y1 - y2))
        if dy > dx:
            dx, dy = dy, dx
        dist_id[i, j] = dmap[dx, dy]

def load_params(path=None):
    f_pair = np.zeros(28)
    f_pair[0] = 1.0
    g_gutz = 0.8
    v_n = np.zeros(28)
    v_s = np.zeros(28)
    v_p = np.zeros(28)
    v_c = np.zeros(28)
    if path is None:
        f_pair[1] = 0.15
        f_pair[2] = 0.05
        f_pair[3] = 0.03
        v_n[1] = -0.05
        v_s[1] = -0.15
        return f_pair, g_gutz, v_n, v_s, v_p, v_c
    vals = np.loadtxt(path)
    p = 0
    f_pair[1:] = vals[p:p+27]; p += 27
    g_gutz = vals[p]; p += 1
    v_n[1:] = vals[p:p+27]; p += 27
    v_s[1:] = vals[p:p+27]; p += 27
    v_p[1:] = vals[p:p+27]; p += 27
    v_c[1:] = vals[p:p+27]; p += 27
    return f_pair, g_gutz, v_n, v_s, v_p, v_c

def eval_psi0_batch(cfgs, params):
    # cfgs: (B, 288)
    f_pair, g_gutz, v_n, v_s, v_p, v_c = params
    B = cfgs.shape[0]
    dn = cfgs[:, :NS]
    up = cfgs[:, NS:]
    F_mat = f_pair[dist_id]
    Vn = v_n[dist_id]
    Vs = v_s[dist_id]
    Vp = v_p[dist_id]
    Vc = v_c[dist_id]

    logabs = np.empty(B, dtype=np.float64)
    signs = np.empty(B, dtype=np.int8)
    for b in range(B):
        r_dn = np.flatnonzero(dn[b])
        r_up = np.flatnonzero(up[b])
        s, la = np.linalg.slogdet(F_mat[np.ix_(r_up, r_dn)])
        logabs[b] = la
        signs[b] = int(np.sign(s))

    n = (up + dn).astype(np.float64)
    nv = n - N_BAR
    sv = (up - dn).astype(np.float64)
    pv = (up != dn).astype(np.float64)
    nd = np.sum(up * dn, axis=1).astype(np.float64)
    J = (g_gutz * nd
         + 0.5 * np.einsum('bi,ij,bj->b', nv, Vn, nv)
         + 0.5 * np.einsum('bi,ij,bj->b', sv, Vs, sv)
         + 0.5 * np.einsum('bi,ij,bj->b', pv, Vp, pv)
         + np.einsum('bi,ij,bj->b', nv, Vc, pv))
    return logabs + J, signs

def main():
    param_path = sys.argv[1] if len(sys.argv) > 1 and sys.argv[1] != "default" else None
    dump_path = sys.argv[2] if len(sys.argv) > 2 else "check_dump.txt"
    alpha = float(sys.argv[3]) if len(sys.argv) > 3 else -0.02
    eshift = float(sys.argv[4]) if len(sys.argv) > 4 else -570.0

    inst = json.load(open("instance.json"))
    sys_obj = qham.build(inst)
    H = sys_obj.hamiltonian
    params = load_params(param_path)

    cfgs = []
    cpp_log0, cpp_s0, cpp_e0, cpp_log1, cpp_s1, cpp_e1 = [], [], [], [], [], []
    with open(dump_path) as fh:
        for line in fh:
            parts = line.strip().split()
            cfgs.append([int(c) for c in parts[0]] + [int(c) for c in parts[1]])
            cpp_log0.append(float(parts[2])); cpp_s0.append(int(parts[3])); cpp_e0.append(float(parts[4]))
            cpp_log1.append(float(parts[5])); cpp_s1.append(int(parts[6])); cpp_e1.append(float(parts[7]))
    cfgs = np.array(cfgs, dtype=np.int8)
    n_cfg = len(cfgs)

    py_log0, py_s0 = eval_psi0_batch(cfgs, params)
    max_log0_err = float(np.max(np.abs(py_log0 - np.array(cpp_log0))))
    sign0_ok = int(np.sum(py_s0 == np.array(cpp_s0)))

    # Batch get_conn_padded for all n_cfg configs!
    conns, mels = H.get_conn_padded(cfgs)
    conns = np.asarray(conns)
    mels = np.asarray(mels)

    max_e0_err = 0.0
    e0_rs26_list = []
    for i in range(n_cfg):
        nz = np.abs(mels[i]) > 1e-13
        c_nz = conns[i, nz]
        m_nz = mels[i, nz]
        lp, sp = eval_psi0_batch(c_nz, params)
        e0_rs26 = float(np.sum(m_nz * (sp * py_s0[i]) * np.exp(lp - py_log0[i])))
        e0_rs26_list.append(e0_rs26)
        max_e0_err = max(max_e0_err, abs(e0_rs26 - cpp_e0[i]))

    # Also verify exact 1-step Lanczos E1 on config 0 (batched!)
    nz0 = np.abs(mels[0]) > 1e-13
    c0_nz = conns[0, nz0]
    m0_nz = mels[0, nz0]
    lp0, sp0 = eval_psi0_batch(c0_nz, params)
    c2_all, m2_all = H.get_conn_padded(c0_nz)
    c2_all = np.asarray(c2_all)
    m2_all = np.asarray(m2_all)
    f0 = 1.0 + alpha * (e0_rs26_list[0] - eshift)
    e1_rs26 = 0.0
    for j in range(len(c0_nz)):
        nz2 = np.abs(m2_all[j]) > 1e-13
        lpp, spp = eval_psi0_batch(c2_all[j, nz2], params)
        e0_p = float(np.sum(m2_all[j, nz2] * (spp * sp0[j]) * np.exp(lpp - lp0[j])))
        fp = 1.0 + alpha * (e0_p - eshift)
        e1_rs26 += float(m0_nz[j]) * (sp0[j] * py_s0[0]) * np.exp(lp0[j] - py_log0[0]) * (fp / f0)
    e1_err = abs(e1_rs26 - cpp_e1[0])

    print(f"Checked {n_cfg} configs against research-stable 2.6 NetKet Hubbard Hamiltonian:")
    print(f"  sign0 match:       {sign0_ok}/{n_cfg}")
    print(f"  max |d log|psi0|| = {max_log0_err:.3e}")
    print(f"  max |d E_loc0|    = {max_e0_err:.3e} (total energy, 144 sites)")
    print(f"  |d E_loc1| [cfg0] = {e1_err:.3e} (exact 1-step Lanczos, E1={e1_rs26:.8f} vs cpp={cpp_e1[0]:.8f})")
    assert sign0_ok == n_cfg and max_log0_err < 1e-11 and max_e0_err < 1e-10 and e1_err < 1e-10

if __name__ == "__main__":
    main()
