# Apache-2.0. 90 balanced electrons, square, rs=30: PR #152 baseline (transferred SJB + reciprocal/quarter layer + flat-profile wavelength correction)
# plus scale * (no-fit three-electron patch, exchange/patch.py frozen start), backlog item C-01.
# Prepared by an AI system (Grok Bot, Hubbard research line), not checked by a person.
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import jax, jax.numpy as jnp
import importlib.util
def _load(name):
    spec = importlib.util.spec_from_file_location(name + "_c01_" + os.path.basename(os.path.dirname(os.path.abspath(__file__))),
                                                  os.path.join(os.path.dirname(os.path.abspath(__file__)), name + ".py"))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m
BS = _load("base_state")
log_patch23 = _load("patch_layer").log_patch23

def build(instance):
    p = instance["params"]
    n = int(p["N_up"]) + int(p["N_dn"]); rs = float(p["rs"])
    base = BS.build(instance)
    def apply_fn(params, x):
        s, l = base(params, x)
        pf = jnp.asarray(params["patch"]); sc = jnp.asarray(params["scale"])
        return s, l + jax.vmap(lambda y: sc * log_patch23(y.reshape(n, 2) / rs, pf))(x)
    return apply_fn
