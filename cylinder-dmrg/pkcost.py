"""Verifier cost of packed states: pkcost.py INSTANCE_ID PACKED_DIR..."""
import sys, os, json, glob, numpy as np
sys.path.insert(0, os.environ.get('QMBL_VERIFIER', '/home/claude/verifier')); from qrec_verify import mps as VM
iid = sys.argv[1]; inst = json.load(open(f"{os.environ.get('QMBL_DATA', '/home/claude/pub/qmbl/data')}/{iid}.json")); N = inst['n_sites']; mpo = None
for p in sys.argv[2:]:
    m = json.load(open(p+'/meta.json')); dims = [{} for _ in range(N+1)]
    if mpo is None: mpo = VM.build_mpo(inst, np.array(m['order'])); dp = VM.BASES[VM.hamiltonian_terms(inst, None)[0]]
    for f in glob.glob(p+'/part*.npz'):
        z = np.load(f)
        for key in z.files:
            v = [int(x) for x in key.split('_')]; k = v[0]; sh = z[key].shape; dims[k][(v[2], v[3])] = sh[0]; dims[k+1][(v[6], v[7])] = sh[1]
    chi = [sum(n*(q[1]+1) for q, n in x.items()) for x in dims]; c = VM.cost_estimate(chi, mpo.bond_dims, dp); print(p, 'chi', max(chi), 'multiplets', max(sum(x.values()) for x in dims), {k: round(c[k], 1) for k in ('tflop_energy', 'gb_energy')}, 'E/N', float.fromhex(m['energy'])/N/(4 if m['basis'] != 'electron' else 1))
