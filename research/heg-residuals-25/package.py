"""Build a standalone research candidate from the exact PR 39 module and its unchanged NPZ."""
import hashlib
import json
from pathlib import Path

base = Path("39/state.py").read_bytes()
assert hashlib.sha256(base).hexdigest()=="0a550cabaf710bfa0c143a06fbcbc1ce41919ed92eb5d995a9c5d70ad4c72b83"
spec = json.loads(Path("closure-frozen.json").read_text())
source = base.decode().replace("def build(instance):", "def base_build(instance):")
source += f"""

# Fixed-node experiment for square_21_P_21_0_40 only. Smooth bounded
# symmetric multiplier. Each triad sums to zero, ensuring translation symmetry.
def correction(x):
    k0 = 2*np.pi/(40*np.sqrt(21*np.pi))
    z = x.reshape(-1,21,2)
    a = jnp.asarray({spec["coefficients"]})
    t = -({spec["center"]})
    grid = np.array([(i,j) for i in range(-5,6) for j in range(-5,6) if (i,j)>(0,0)])
    for index,m in enumerate([16,18,20,25,26,29]):
        k = grid[(grid*grid).sum(1)==m]*k0
        ph = z @ jnp.asarray(k.T)
        re = jnp.cos(ph).sum(1)
        im = jnp.sin(ph).sum(1)
        t = t + a[index]*jnp.mean(re*re+im*im,axis=1)/21
    k = np.array({spec['triangles']}).reshape(-1,2)*k0
    ph = z @ jnp.asarray(k.T)
    re = jnp.cos(ph).sum(1).reshape(len(z),-1,3)
    im = jnp.sin(ph).sum(1).reshape(len(z),-1,3)
    prod = ((re[:,:,0]*re[:,:,1] - im[:,:,0]*im[:,:,1])*re[:,:,2]
            -(re[:,:,0]*im[:,:,1] + im[:,:,0]*re[:,:,1])*im[:,:,2])
    term = prod - jnp.sum(re*re+im*im,axis=2) + 42.
    t = t + a[6]*jnp.mean(term,axis=1)/(21**1.5)
    return jnp.tanh(t)


def build(instance):
    if instance["instance_id"] != "HEG2D/square_21_P_21_0_40":
        raise ValueError("expected the polarized 21-electron square at rs=40")
    original = base_build(instance)
    def apply(params,x):
        sign, logabs = original(params,x)
        return sign, logabs + correction(x)
    return apply
"""
assert "def base_build(instance)" in source
Path("candidate.py").write_text(source)
print("candidate.py",hashlib.sha256(source.encode()).hexdigest())
