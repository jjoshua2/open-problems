"""Square/cubic Gamma states. Python/NumPy reference or JAX verifier entry point.

Base form and 36 coefficients from patunz/qmbl-heg2d 7ea9812 (Apache-2.0).
New periodic-field correction here replaces all earlier post-base layers.
"""
import itertools
import json
from pathlib import Path

import numpy as np


def params_for(instance, variant="primary"):
    p = instance["params"]
    n = int(p["N_up"]) + int(p["N_dn"])
    key = f"{n}_{int(p['rs'])}"
    trial = json.loads(Path(__file__).with_name("trials.json").read_text())[key]
    directory = Path(__file__).parent
    if variant == "combined":
        if n != 14:
            raise ValueError("The fitted spectrum is 3D only")
        q = json.loads((directory/"spectrum.json").read_text())[str(int(p["rs"]))]
        trial["spectrum"] = [q["scale"], q["center"]]
    elif variant == "bridge":
        if key not in ("14_40", "14_70", "14_90"):
            raise ValueError("No frozen projection for this cell")
        result = directory/"results"/f"bridge{int(p['rs'])}.json"
        trial["correction"] = json.loads(result.read_text())["bridge"]
    elif variant == "refit":
        trial["correction"] = json.loads((directory/"refit.json").read_text())[key]
    elif variant != "primary":
        raise ValueError("Unknown trial")
    return {k: np.asarray(v, dtype=np.float64) for k, v in trial.items()}


def make(instance, xp):
    p = instance["params"]
    up, dn = int(p["N_up"]), int(p["N_dn"])
    n, r = up + dn, float(p["rs"])
    d = {"HEG3D": 3, "HEG2D": 2}[instance["model"]]
    if (d, instance["lattice"]) not in [(2, "square"), (3, "sc")]:
        raise ValueError("Square or simple cubic only")
    if p.get("twist", "Gamma") != "Gamma" or (n == 14) != (d == 3):
        raise ValueError("Unsupported geometry")
    if (up, dn) not in [(7,7), (13,13), (21,21), (21,0), (37,0)] or int(r) != r:
        raise ValueError("Unsupported population or radius")
    L = (n * (np.pi if d == 2 else 4*np.pi/3)) ** (1/d)
    k = 2*np.pi/L
    half = sorted((v for v in itertools.product(range(-6, 7), repeat=d)
                   if v > (0,)*d), key=lambda v: sum(t*t for t in v))
    modes = np.array(half)
    norm = (modes*modes).sum(1)
    shells = [xp.asarray(modes[norm == s] * k) for s in np.unique(norm)[:4]]
    spin = np.arange(n) < up
    same = xp.asarray(spin[:, None] == spin[None, :])
    mask = xp.asarray(~np.eye(n, dtype=bool))

    if d == 3:
        from scipy.special import erfc
        t0 = np.pi*26*50**2/(2*5382.305237705831)*(r/50)**1.5
        vectors = modes[norm*k*k <= 36]*k
        q = np.linalg.norm(vectors, axis=1)
        z = q**2/4
        weight = -(1+r/20)*t0/r*3/n/q**2*erfc(2*np.sqrt(t0)*q/r)
        weight *= np.exp(-z)*z*(1-2*z/7)

    def single(params, x):
        b, c = xp.asarray(params["base"]), xp.asarray(params["correction"])
        pos = x.reshape(n, d)/r
        dx = pos[:, None, :] - pos[None, :, :]
        diff = dx - L*xp.round(dx/L)
        dist = r*xp.sqrt(xp.where(mask, (diff**2).sum(-1), 1.))
        cutoff = L*r/2
        cut = xp.where(mask & (dist < cutoff), (dist-cutoff)**3, 0.)

        def radial(start, cusp):
            a = b[start:start+8]
            if cusp:
                slope = (3*cutoff**2*a[0]-cusp)/cutoff**3
                a = xp.concatenate((a[:1], xp.reshape(slope, (1,)), a[1:]))
            val = 0.
            for q in a[::-1]:
                val = val*dist+q
            return cut*val

        u = xp.where(same, radial(0, 1/(d+1)), radial(8, 1/(d-1)))
        eta = xp.where(same, radial(16, 0), radial(24, 0))
        y = pos+(diff*eta[..., None]).sum(1)
        logamp, sign = u.sum()/2, 1.
        for j, G in enumerate(shells):
            ph = pos @ G.T
            power = xp.cos(ph).sum(0)**2 + xp.sin(ph).sum(0)**2
            logamp += b[32+j]*(power-n).sum()
        for group in (y[:up], y[up:]):
            if not len(group):
                continue
            phase = group @ xp.asarray(k*modes[:len(group)//2].T)
            mat = xp.concatenate((xp.ones((len(group), 1)), xp.cos(phase), xp.sin(phase)), 1)
            s, logdet = xp.linalg.slogdet(mat)
            sign *= s
            logamp += logdet

        # The trigonometric distance and vector need no minimum-image cutoff.
        t = (1-xp.cos(k*dx)).sum(-1)/k**2
        v = xp.sin(k*dx)/k
        arg = c[55]
        for j, width in enumerate((.48, .68, .95, 1.35)):
            a = c[11*j:11*j+8]
            w = xp.exp(-t/width**2)*mask
            fields = []
            for channel, select in enumerate((same, ~same)):
                g = w*select
                z = g[..., None]*v
                net = z.sum(1)
                arg = arg + a[channel]*g.sum()/2
                arg = arg + a[5+channel]*((net**2).sum()-(z**2).sum())
                fields.append(net)
            arg = arg + 2*a[7]*(fields[0]*fields[1]).sum()
        if "spectrum" in params:
            scale, center = params["spectrum"]
            ph = pos @ xp.asarray(vectors.T)
            power = xp.cos(ph).sum(0)**2 + xp.sin(ph).sum(0)**2
            logamp += xp.tanh(scale*(xp.asarray(weight) @ (power-n)-center))
        return sign, logamp+xp.tanh(arg)
    return single


def build(instance):
    import jax
    import jax.numpy as jnp
    return jax.vmap(make(instance, jnp), in_axes=(None, 0))


def numpy_batch(instance, params, x):
    single = make(instance, np)
    return np.asarray([single(params, row) for row in x]).T
