s=open('/home/claude/w/research/heg3d-cubes/claude-q14/pkg/state.py').read()
def R(a,b):
    global s
    assert s.count(a)==1,(s.count(a),a); s=s.replace(a,b)
R('"""Unpolarized 3D electron gas in a simple cubic cell at the Gamma point (closed shells):','"""3D electron gas in the primitive fcc cell at the Gamma point, any N_up and N_dn (odd, or N_dn = 0):')
R("with x = r/Lc, Lc = L/2, and vanish for x >= 1.","with x = r/Lc and vanish for x >= 1;\nLc is the inscribed radius of the Wigner-Seitz cell, and d_ij is the nearest image.")
R("spin sign. The four","spin sign. Each determinant holds the constant and cos, sin of the k vectors in m_up, m_dn (integer coordinates in\nthe reciprocal basis, one of each +-k pair). The four")
i=s.index("def _half"); j=s.index("    def poly(")
s=s[:i]+'''def _half(B, unit, mmax=4):
    """one of each +-G pair near the origin with |G|^2 in units of `unit`, rounded so that shells are exact"""
    r = range(-mmax, mmax + 1)
    m = np.array([(a, b, c) for a in r for b in r for c in r if (a, b, c) > (0, 0, 0)])
    G = m @ B
    return G, np.round((G ** 2).sum(1) / unit, 9)


def build(instance):
    if instance["model"] != "HEG3D" or instance["lattice"] != "fcc":
        raise ValueError("written for HEG3D on the fcc cell")
    p = instance["params"]
    if p.get("twist", "Gamma") != "Gamma":
        raise ValueError("Gamma twist only")
    nu, nd, rs = int(p["N_up"]), int(p["N_dn"]), float(p["rs"])
    n = nu + nd
    omega = n * 4.0 * np.pi / 3.0 * rs ** 3
    ac = (4.0 * omega) ** (1.0 / 3.0)                   # side of the conventional cube
    h = ac / 2.0
    A = h * np.array([[0.0, 1, 1], [1, 0, 1], [1, 1, 0]])
    B = 2.0 * np.pi * np.linalg.inv(A).T
    lc = ac / 8.0 ** 0.5
    vec, e = _half(B, (2.0 * np.pi) ** 2 / omega ** (2.0 / 3.0))
    levels = np.unique(e)
    up = np.arange(n) < nu
    same = up[:, None] == up[None, :]
    pick = jnp.asarray(same.astype(float))
    spin = jnp.asarray(np.where(up, 1.0, -1.0))
    far = jnp.asarray(np.eye(n) * 4.0 * ac * ac)

    def nearest(d):                                     # reduce to the cube, then to the rhombic dodecahedron
        d = d - ac * jnp.round(d / ac)
        a = jnp.abs(d)
        low = jnp.min(a, -1, keepdims=True)
        move = (jnp.sum(a, -1, keepdims=True) - low > h) & (a > low)
        return d - jnp.where(move, h * jnp.sign(d), 0.0)

'''+s[j:]
R("G = jnp.asarray(vec[keep] * q)","G = jnp.asarray(vec[keep])")
R("        d = d - L * jnp.round(d / L)\n","        d = nearest(d)\n")
i=s.index("        for ys in (y[:m], y[m:]):"); j=s.index("        return sign, la\n")
s=s[:i]+'''        for ys, mk in ((y[:nu], params["m_up"]), (y[nu:], params["m_dn"])):
            if ys.shape[0] == 0:
                continue
            a = ys @ (mk @ jnp.asarray(B)).T
            M = jnp.concatenate([jnp.ones((ys.shape[0], 1)), jnp.cos(a), jnp.sin(a)], axis=1)
            sg, l = jnp.linalg.slogdet(M)
            sign, la = sign * sg, la + l
'''+s[j:]
R("""        M = jnp.einsum("cia,dia->cd", V, V)
        la = la + jnp.sum(params["T"] * M)
""","""        w = jnp.einsum("cia,cd,dia->i", V, params["T"], V)
        cap = params["cap"]                             # keeps crowded configurations from gaining weight
        la = la + cap * jnp.sum(jnp.tanh(w / cap))
""")
R("+ sum_i sum_{c<=d} t_cd (2 - delta_cd) V_ic . V_id +","+ sum_i cap tanh(w_i / cap), w_i = sum_{cd} T_cd V_ic . V_id,  +")
R("V.append(jnp.sum(f[..., None] * d, axis=1))","V.append(jnp.einsum(\"ij,ija->ia\", f, d))")
R("y = r + jnp.sum(eta[..., None] * d, axis=1)","y = r + jnp.einsum(\"ij,ija->ia\", eta, d)")
open('pkg/state.py','w').write(s)
s=open('export.py').read()
s=s.replace("return dict(u_same","mk=[np.round(k@g.A.T/2/np.pi) for k in g.ks]; return dict(m_up=mk[0],m_dn=mk[1],u_same"); open('export.py','w').write(s)
s=open('/home/claude/w/research/heg3d-cubes/claude-q14/vscore.py').read()
def R(a,b):
    global s
    assert s.count(a)==1,(s.count(a),a); s=s.replace(a,b)
R("sys.argv[1],sys.argv[2],int(sys.argv[3]),","sys.argv[1],sys.argv[2],tuple(int(v) for v in sys.argv[3].split(':')),"); R("PARAMFILE N RS","PARAMFILE NU:ND RS")
R("I=export.inst(n,rs);","I=export.inst(n,rs); n=g.n;"); R("tgt=json.load(open(H+'/bars.json')).get(f'{n}_{rs:g}')","tgt=json.load(open(H+'/bars.json')).get(I['instance_id'][6:])")
R("reference='Kwon, Ceperley, Martin 1998'","reference='Azadi, Drummond 2022'"); R("*cell.A[0,0]/n**(1/3)","*float(np.mean(np.linalg.norm(cell.A,axis=1)))/n**(1/3)"); R("np.random.default_rng(seed).uniform(0,g.L,(n_chains,N))","g.uniform(n_chains,seed)")
open('vscore.py','w').write(s)
import csv,json
b={}
for r in csv.DictReader(open('/home/claude/index/data/untried.csv')):
    if r['group']=='Q-15': b[r['instance'][6:]]=[float(r['to_beat']),float(r['error']),float(r['best_projected'])]
json.dump(b,open('bars.json','w'),indent=0); print(len(b))
s=open('/home/claude/w/research/heg3d-cubes/claude-q14/pack.py').read(); s=s.replace("int(sys.argv[2])","tuple(int(v) for v in sys.argv[2].split(':'))").replace("PARAMFILE N RS","PARAMFILE NU:ND RS"); open('pack.py','w').write(s)
