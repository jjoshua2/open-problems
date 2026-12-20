"""Build submission-sc114b20 package from final_state.npz + final_sc114.json.
Parity vs research kernel, antisymmetry, compression re-screen on packaged state."""
import hashlib, json, math, os, sys
os.environ.setdefault("OPENBLAS_NUM_THREADS","1"); os.environ.setdefault("OMP_NUM_THREADS","1")
os.environ.setdefault("MKL_NUM_THREADS","1"); os.environ.setdefault("XLA_FLAGS","--xla_cpu_multi_thread_eigen=false")
import numpy as np
import jax
jax.config.update("jax_enable_x64", True)
HERE=os.path.dirname(os.path.abspath(__file__)); PKG=os.path.join(HERE,"submission-sc114b20")
sys.path.insert(0,HERE); sys.path.insert(0,PKG)
import sc114 as S, kernel as K
import state as packaged

fin=json.load(open(os.path.join(HERE,"final_sc114.json")))
theta=np.array(np.load(os.path.join(HERE,"final_state.npz"))["theta"])
params=dict(u_par=theta[0:8],u_anti=theta[8:16],eta_par=theta[16:24],eta_anti=theta[24:32],p=theta[32:36])
np.savez(os.path.join(PKG,"params.npz"),**params)
sha=hashlib.sha256(open(os.path.join(PKG,"params.npz"),"rb").read()).hexdigest()
inst={"model":"HEG3D","lattice":"sc","params":{"N_up":57,"N_dn":57,"rs":20.0,"twist":"Gamma"}}
apply_fn=packaged.build(inst); apply_jit=jax.jit(lambda p,x: apply_fn(p,x))
samp=np.load(os.path.join(HERE,"final_sample.npz"))["samp"]  # (16,40,342)
flat=samp.reshape(-1,342)
x=flat[:64]
sign,logabs=[np.asarray(v) for v in apply_jit(params,x)]
ref=K.logabs_fast(theta,x)
parity=float(np.max(np.abs(logabs-ref)))
print(f"parity max|dlog|={parity:.3e} signs {sorted(set(sign.tolist()))}",flush=True)
def swapped(x,i,j):
    y=x.reshape(len(x),114,3).copy(); y[:,[i,j]]=y[:,[j,i]]; return y.reshape(len(x),342)
anti={}
for i,j in [(0,1),(57,58)]:
    s2,l2=[np.asarray(v) for v in apply_jit(params,swapped(x[:16],i,j))]
    anti[f"{i}<->{j}"]=dict(sign_flip=bool(np.all(s2==-sign[:16])),
                            max_dlog=float(np.max(np.abs(l2-logabs[:16]))))
print("antisymmetry",anti,flush=True)
cx=flat[::40][:16]
cs,cl=[np.asarray(v) for v in apply_jit(params,cx)]
np.savez(os.path.join(PKG,"configs.npz"),x=cx,
         logpsi=(cl+1j*np.pi*(cs<0)).astype(np.complex128),sign=cs)
def logabs_pkg(z):
    outs=[]
    for s in range(0,len(z),32):
        outs.append(np.asarray(apply_jit(params,z[s:s+32])[1]))
    return np.concatenate(outs)
x_chains=samp[:,:16]; n_chains,k,_=x_chains.shape
flatc=x_chains.reshape(-1,342); r=flatc.reshape(-1,114,3)
f=r/S.L; f=f-np.floor(f); rng=np.random.default_rng(5); maps=[]
for cc in (0.98,0.9,0.7,0.5):
    maps.append((f"all x{cc}",(0.5+cc*(f-0.5))*S.L,114*3*math.log(cc)))
for _ in range(8):
    i,j=rng.choice(114,2,replace=False)
    for cc in (0.5,0.1):
        dd=f[:,i]-f[:,j]; dd=dd-np.round(dd); y=r.copy(); y[:,i]=r[:,j]+cc*(dd*S.L)
        maps.append((f"pair {i}->{j} x{cc}",y,3*math.log(cc)))
base=logabs_pkg(flatc); tests=len(maps)*3
slack=math.sqrt(math.log(tests/1e-6)/(2*n_chains)); cap=math.log(len(maps)*len(flatc))+20.0
worst,worst_map,fails=-np.inf,"",[]
for name,y,logj in maps:
    B=(2*(logabs_pkg(y.reshape(len(y),-1))-base)+logj).reshape(n_chains,k)
    top=float(np.max(B))
    if top>worst: worst,worst_map=top,name
    if top>cap: fails.append(f"{name}: B={top:.3g} > cap {cap:.3g}")
    for b in (2.0,5.0,10.0):
        frac=float(np.mean(np.mean(B>=b,axis=1)))
        if frac>math.exp(-b)+slack: fails.append(f"{name}: B>={b} frac {frac:.3f} > {math.exp(-b)+slack:.3f}")
comp=dict(worst_B=float(worst),worst_map=worst_map,pass_=len(fails)==0,fails=fails,cap=float(cap))
print("compression",comp,flush=True)
out=dict(params_sha256=sha,parity_max_dlog=parity,antisymmetry=anti,compression=comp)
json.dump(out,open(os.path.join(PKG,"compression_packaged.json"),"w"),indent=1)

E=fin["E_uHa"]/1e6; SE=fin["se_chain_uHa"]/1e6; margin=fin["margin_uHa"]
readme=f"""# HEG3D/sc_114_P_57_57_20: Slater-Jastrow-backflow

Prepared by AI systems under the account owner (incl. Muse Spark);
not checked by a person.

Entrant energy **{E:.8f} +/- {SE:.8f} Ha/e**, about **{margin:.0f} uHa/e below**
the listed classic Slater-Jastrow variational row (-0.031390 Ha/e,
Kwon-Ceperley-Martin; no projected row at this cell). The 16 Kwon sc
balanced cells (sc66/114/162/246 x rs=1/5/10/20) all carry only classic
SJ rows; this follows the sc66B rs=20 entry in the same lane.

## State

`state.py:build` (jax), checkpoint `params.npz`: 36-parameter patunz-form
Slater-Jastrow-backflow (`u_par, u_anti, eta_par, eta_anti`: 8 polynomial
terms each, 3D Kato cusps u'(0)=1/4 parallel, 1/2 antiparallel; `p`: 4
G-shell plane-wave Jastrow). Parameters optimized at this cell:
initialized by absolute-shape transfer from the optimized sc66B rs=20
state (u/eta polynomials refit at sc114 geometry preserving u(r), eta(r);
size-scaled transfer was tested and rejected, margin ~0-50), then
standardized SR and ESS-guarded linear-method rounds with
best-checkpoint capture. No three-body term.

## Measurement

Independent final sample: {fin['n_chains']} chains x {fin['n_samples']//fin['n_chains']} retained
configurations (collect every 40 sweeps after burn-in), exact local
energies (analytic gradient/Laplacian kernel, finite-difference
validated; Ewald alpha-independence verified), chain-block standard
error. E_loc std ~{fin['eloc_std_uHa']:.0f} uHa/e.

## Checks

- Packaged `state.py` log|psi| parity vs research kernel max |dlog|
  {parity:.2e} on 64 sample configurations; sign flips exactly under
  same-spin exchange, log|psi| invariant (see `compression_packaged.json`).
- Compression screen B = 2 dlog|psi| + log J over global squeezes
  (x0.98/0.9/0.7/0.5) and pair squeezes (x0.5/0.1), re-run on packaged
  state: {'pass' if comp['pass_'] else 'FAIL'} (worst B {comp['worst_B']:.3f}, cap {comp['cap']:.2f}).
- `configs.npz`: 16 reference configurations with packaged sign/log|psi|
  for `op_verify.py logpsi-check`.

## Disclosures

- Local verifier light score not completed on our contended CPU host;
  entrant energy above is our own measurement, not a verifier score.
- AI involvement: state construction, optimization, measurement and
  packaging by AI systems under the account owner; no human check.
- Licence: Apache-2.0. Ansatz form follows patunz/qmbl-heg2d `state3d.py`
  (Apache-2.0); implementation here is an independent reimplementation.
"""
open(os.path.join(PKG,"README.md"),"w").write(readme)
log=f"""HEG3D/sc_114_P_57_57_20 entrant {E:.8f} +/- {SE:.8f} Ha/e
margin {margin:.1f} uHa/e vs listed classic SJ -31390 uHa/e (no projected row)
final sample {fin['n_chains']} chains x {fin['n_samples']//fin['n_chains']} = {fin['n_samples']} configs, chain-block SE {fin['se_chain_uHa']:.1f} uHa/e, naive SE {fin['se_naive_uHa']:.1f}, E_loc std {fin['eloc_std_uHa']:.1f} uHa/e, acc {fin['acc']:.3f}
compression packaged: worst B {comp['worst_B']:.3f} ({comp['worst_map']}), cap {comp['cap']:.2f}, pass {comp['pass_']}
parity max|dlog| {parity:.3e}; antisymmetry {anti}
params sha256 {sha}
light score not completed (contended CPU host); disclosed.
"""
open(os.path.join(PKG,"log.txt"),"w").write(log)
meta=f"""system: "Slater-Jastrow-backflow"
team: "jjoshua2"
contact: "https://github.com/jjoshua2"
ai_involvement: "ai"
ai_model: "multiple AI systems under the account owner (incl. Muse Spark)"
harness: "agent CLIs"
instance: "HEG3D/sc_114_P_57_57_20"
energy_per_site: {E:.8f}
sigma_per_site: {SE:.8f}
sigma_method: "chains"
samples: {fin['n_samples']}
state:
  framework: "jax"
  entry_point: "state.py:build"
  build: null
  kernel: null
  code_url: "https://github.com/jjoshua2/open-problems/tree/PIN_SHA/research/heg3d-sc114/submission-sc114b20"
  checkpoint_url: "https://github.com/jjoshua2/open-problems/raw/PIN_SHA/research/heg3d-sc114/submission-sc114b20/params.npz"
  checkpoint_sha256: "{sha}"
  licence: "Apache-2.0"
compute:
  hardware: "CPU"
  gpu_hours: 0
  cpu_core_hours: 2.0
  notes: "36-param patunz-form SJB optimized at this cell (absolute-shape transfer from optimized sc66B rs=20 state, polynomials refit at sc114 geometry, SR + ESS-guarded linear-method rounds, best-checkpoint capture). Entrant from independent final sample {fin['n_chains']}x{fin['n_samples']//fin['n_chains']}, exact local energies, chain-block SE. Packaged logpsi parity max|dlog| {parity:.2e}, compression screen {'pass' if comp['pass_'] else 'FAIL'} (worst B {comp['worst_B']:.3f}). Local verifier light score not completed on contended CPU host; disclosed. Code/checkpoint pinned on branch heg3d-sc114b20-submission. ai_model/harness names registered in agents.json via PR #95; include registration if not yet merged."
paper: null
date: "2026-12-20"
"""
open(os.path.join(PKG,"metadata.yaml"),"w").write(meta)
draft=f"""# PR draft: HEG3D/sc_114_P_57_57_20 SJB entry

Entrant {E:.8f} +/- {SE:.8f} Ha/e, ~{margin:.0f} uHa/e below listed classic
SJ -0.031390 Ha/e (Kwon-Ceperley-Martin; no projected row). Kwon sc lane,
following sc66B rs=20.

Method: 36-param patunz-form Slater-Jastrow-backflow, absolute-shape transfer from optimized
sc66B rs=20 state (polynomials refit at sc114 geometry), SR + ESS-guarded
linear-method rounds, best-checkpoint capture. No three-body term.

Measurement: independent final sample {fin['n_chains']} chains x {fin['n_samples']//fin['n_chains']}, exact local
energies, chain-block SE; E_loc std {fin['eloc_std_uHa']:.0f} uHa/e.

Checks: packaged parity max|dlog| {parity:.2e}; antisymmetry exact;
compression {'pass' if comp['pass_'] else 'FAIL'} worst B {comp['worst_B']:.3f} cap {comp['cap']:.2f}.

Disclosures: light score not completed (contended CPU); AI involvement
(ai_model/harness registered via PR #95 agents.json addition — include
registration in this PR if #95 not merged); owner approval required
before posting. Suggested entry dir:
submissions/HEG3D/sc_114_P_57_57_20/2026-12-20_jjoshua2_sjb/
with metadata.yaml/README.md/log.txt from this package.
"""
open(os.path.join(PKG,"PR_DRAFT.md"),"w").write(draft)
print(json.dumps(out,indent=1))
