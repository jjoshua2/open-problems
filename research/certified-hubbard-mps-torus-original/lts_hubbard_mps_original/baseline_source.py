# Adapted only for trial generation from raidwaleed LTS #349888, Apache-2.0.
def train_baseline():
    Lx, Ly = 8, 8; n_sites = 64; n_up = 28; n_dn = 28
    y_seq = [0, 7, 1, 6, 2, 5, 3, 4]
    coords = [(x, y) for x in range(Lx) for y in y_seq]
    idx_of = {c: i for i, c in enumerate(coords)}

    bonds_cyl, bonds_tor, bonds_wrap = [], [], []
    for x in range(Lx):
        for y in range(Ly):
            a = idx_of[(x, y)]
            by = idx_of[(x, (y + 1) % Ly)]
            bonds_cyl.append((min(a, by), max(a, by)))
            bonds_tor.append((min(a, by), max(a, by)))
            bx = idx_of[((x + 1) % Lx, y)]
            bonds_tor.append((min(a, bx), max(a, bx)))
            if x + 1 < Lx:
                bonds_cyl.append((min(a, bx), max(a, bx)))
            else:
                bonds_wrap.append((min(a, bx), max(a, bx)))
    bonds_cyl = sorted(set(bonds_cyl))
    bonds_tor = sorted(set(bonds_tor))
    bonds_wrap = sorted(set(bonds_wrap))
    check(len(bonds_tor) == 128 and len(bonds_wrap) == 8 and len(bonds_cyl) == 120, "Torus bond count mismatch")

    mpo_cyl = build_sparse_mpo(n_sites, bonds_cyl, 8.0)
    mpo_tor = build_sparse_mpo(n_sites, bonds_tor, 8.0)
    mpo_wrap = build_sparse_mpo(n_sites, bonds_wrap, 0.0)

    # Anti-phase period-4 vertical stripe product state in exact (N_up=28, N_dn=28) sector
    holes = {(1, 0), (1, 2), (1, 4), (1, 6), (5, 1), (5, 3), (5, 5), (5, 7)}
    pat = [0 if (x, y) in holes else (1 if ((x + y + (1 if 1 < x < 5 else 0)) % 2 == 0) else 2) for x, y in coords]
    check(sum(1 for s in pat if s == 1) == n_up and sum(1 for s in pat if s == 2) == n_dn, "Initial particle count mismatch")
    mps = []; q = (0, 0)
    for k in range(n_sites):
        s = pat[k]
        qn = (q[0] + QN_LOC[s][0], q[1] + QN_LOC[s][1])
        mps.append({(q, s, qn): np.ones((1, 1), dtype=np.float32)})
        q = qn
    check(q == (n_up, n_dn), "Initial MPS quantum number mismatch")

    R_env = [None] * (n_sites + 1); L_env = [None] * (n_sites + 1)
    R_env[n_sites] = {((n_up, n_dn), (n_up, n_dn), 0): np.ones((1, 1), dtype=np.float32)}
    for k in range(n_sites - 1, -1, -1):
        R_env[k] = build_R_mix_f32(R_env[k + 1], mps[k], mps[k], mpo_cyl[k])
    L_env[0] = {((0, 0), (0, 0), 0): np.ones((1, 1), dtype=np.float32)}

    for chi in (96, 224, 416, 672, 1024):
        print("baseline sweep",chi,"elapsed",time.time()-START,flush=True)
        for k in range(n_sites - 1):
            _, mps[k], mps[k + 1] = optimize_2site_f32(
                k, L_env[k], R_env[k + 2], mps[k], mps[k + 1], mpo_cyl[k], mpo_cyl[k + 1], chi, "R", n_lanczos=4)
            L_env[k + 1] = build_L_mix_f32(L_env[k], mps[k], mps[k], mpo_cyl[k])
        for k in range(n_sites - 2, -1, -1):
            _, mps[k], mps[k + 1] = optimize_2site_f32(
                k, L_env[k], R_env[k + 2], mps[k], mps[k + 1], mpo_cyl[k], mpo_cyl[k + 1], chi, "L", n_lanczos=4)
            R_env[k + 1] = build_R_mix_f32(R_env[k + 2], mps[k + 1], mps[k + 1], mpo_cyl[k + 1])

    for k in range(n_sites - 1):
        _, mps[k], mps[k + 1] = optimize_1site_f32(
            k, L_env[k], R_env[k + 1], mps[k], mps[k + 1], mpo_cyl[k], "R", n_lanczos=4)
        L_env[k + 1] = build_L_mix_f32(L_env[k], mps[k], mps[k], mpo_cyl[k])
    for k in range(n_sites - 1, 0, -1):
        _, mps[k], mps[k - 1] = optimize_1site_f32(
            k, L_env[k], R_env[k + 1], mps[k], mps[k - 1], mpo_cyl[k], "L", n_lanczos=4)
        R_env[k] = build_R_mix_f32(R_env[k + 1], mps[k], mps[k], mpo_cyl[k])

    print("baseline cylinder polished", time.time()-START,flush=True)
    del L_env, R_env, mpo_cyl
    phi_wrap = fit_mpo_times_mps_f32(mps, mpo_wrap, n_up, n_dn, chi_fit=448, n_sweeps=1)
    del mpo_wrap

    print("baseline wrap fit ready",time.time()-START,flush=True)
    return mps,phi_wrap,mpo_tor,bonds_tor
