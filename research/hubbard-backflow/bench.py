import sys, time, numpy as np, hubbf as H, pbf
st, d = pbf.load(sys.argv[1]); nc = 4 if len(sys.argv) < 3 else int(sys.argv[2]); x = d["x"][:nc].copy() if "x" in d else H.random_conf(st.geo.lat, nc, *st.N, 1); r = H.seeds(nc, 3); L = st.geo.L
for single in (True, False):
    st.run(x, r, seeded=False, burn=int(sys.argv[3]) if len(sys.argv) > 3 else 4, single=single, eloc=False); t = time.time(); n = 12; _, _, _, i = st.run(x, r, burn=n, ns=1, single=single, eloc=False); t1 = time.time() - t; t = time.time(); oc, oe, ol, i2 = st.run(x, r, ns=n, thin=1, single=single); t2 = time.time() - t
    print("single" if single else "double", f"ms per sweep {1e3 * t1 / n / nc * NT:.2f}, ms per local energy {1e3 * (t2 - t1) / n / nc * NT:.2f}, acc {i[0]:.3f} drift {i[1]:.1e}") if (NT := int(__import__('os').environ.get('OMP_NUM_THREADS', 4))) else 0
