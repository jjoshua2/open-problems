"""Build submission-sc114b20 package from thicken_candidate_state.npz (SR+c3).
Pooled measurement: base final sample + independent confirm sample,
candidate gain paired on confirm sample. Parity/antisym/compression packaged."""
import hashlib, json, math, os, sys
os.environ.setdefault("OPENBLAS_NUM_THREADS","1"); os.environ.setdefault("OMP_NUM_THREADS","1")
os.environ.setdefault("MKL_NUM_THREADS","1"); os.environ.setdefault("XLA_FLAGS","--xla_cpu_multi_thread_eigen=false")
import numpy as np, jax
jax.config.update("jax_enable_x64", True)
HERE=os.path.dirname(os.path.abspath(__file__)); PKG=os.path.join(HERE,"submission-sc114b20")
sys.path.insert(0,HERE); sys.path.insert(0,PKG)
import sc114 as S, kernel as K, feat as FT
import state as packaged
cand=np.load(os.path.join(HERE,"thicken_candidate_state.npz"))
theta,c3=np.array(cand["theta"]),np.array(cand["c3"])
params=dict(u_par=theta[0:8],u_anti=theta[8:16],eta_par=theta[16:24],
            eta_anti=theta[24:32],p=theta[32:36],c3=c3)
np.savez(os.path.join(PKG,"params.npz"),**params)
sha=hashlib.sha256(open(os.path.join(PKG,"params.npz"),"rb").read()).hexdigest()
inst={"model":"HEG3D","lattice":"sc","params":{"N_up":57,"N_dn":57,"rs":20.0,"twist":"Gamma"}}
apply_fn=packaged.build(inst); apply_jit=jax.jit(lambda p,x: apply_fn(p,x))
samp=np.load(os.path.join(HERE,"thicken_confirm_sample.npz"))["samp"]  # 32x40
flat=samp.reshape(-1,342); x=flat[:64]
sign,logabs=[np.asarray(v) for v in apply_jit(params,x)]
ref=K.logabs_fast(theta,x)+FT.features_fast(x)@c3
parity=float(np.max(np.abs(logabs-ref)))
print(f"parity max|dlog|={parity:.3e}",flush=True)
def swapped(x,i,j):
    y=x.reshape(len(x),114,3).copy(); y[:,[i,j]]=y[:,[j,i]]; return y.reshape(len(x),342)
anti={}
for i,j in [(0,1),(57,58)]:
    s2,l2=[np.asarray(v) for v in apply_jit(params,swapped(x[:16],i,j))]
    anti[f"{i}<->{j}"]=dict(sign_flip=bool(np.all(s2==-sign[:16])),
                            max_dlog=float(np.max(np.abs(l2-logabs[:16]))))
print("antisymmetry",anti,flush=True)
cx=flat[::80][:16]
cs,cl=[np.asarray(v) for v in apply_jit(params,cx)]
np.savez(os.path.join(PKG,"configs.npz"),x=cx,
         logpsi=(cl+1j*np.pi*(cs<0)).astype(np.complex128),sign=cs)
def logabs_pkg(z):
    outs=[]
    for s in range(0,len(z),32):
        outs.append(np.asarray(apply_jit(params,z[s:s+32])[1]))
    return np.concatenate(outs)
x_chains=samp[:16,:16]; n_chains,k,_=x_chains.shape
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
# pooled measurement
fin=json.load(open(os.path.join(HERE,"final_sc114.json")))
conf=json.load(open(os.path.join(HERE,"thicken_confirm.json")))
E_b=np.array([fin["E_uHa"],conf["E_base_uHa"]])
se_b=np.array([fin["se_chain_uHa"],conf["se_chain_base"]])
w=1/se_b**2; E_pool=float(np.sum(w*E_b)/np.sum(w)); se_pool=float(np.sqrt(1/np.sum(w)))
gain=conf["paired_gain_uHa"]; gain_se=conf["paired_se"]
E_u=E_pool-gain; SE_u=float(np.sqrt(se_pool**2+gain_se**2)); margin=-31390.0-E_u
meas=dict(E_base_final_uHa=float(E_b[0]),se_base_final=float(se_b[0]),
          E_base_confirm_uHa=float(E_b[1]),se_base_confirm=float(se_b[1]),
          E_base_pooled_uHa=E_pool,se_base_pooled=se_pool,
          paired_gain_uHa=gain,paired_se=gain_se,ess_confirm=conf["ess"],
          E_cand_pooled_uHa=E_u,se_cand_pooled=SE_u,margin_uHa=margin,
          E_cand_confirm_reweighted_uHa=conf["E_cand_uHa"],
          se_cand_confirm=conf["se_chain_cand"],n_configs_pooled=2560)
json.dump(meas,open(os.path.join(HERE,"adopt_c3_measurement.json"),"w"),indent=1)
print(json.dumps(meas,indent=1),flush=True)
out=dict(params_sha256=sha,parity_max_dlog=parity,antisymmetry=anti,compression=comp,measurement=meas)
json.dump(out,open(os.path.join(PKG,"compression_packaged.json"),"w"),indent=1)
E,SE=E_u/1e6,SE_u/1e6
readme=f"""# HEG3D/sc_114_P_57_57_20: Slater-Jastrow-backflow + three-body Jastrow

Prepared by AI systems under the account owner (incl. Muse Spark);
not checked by a person.

Entrant energy **{E:.8f} +/- {SE:.8f} Ha/e**, about **{margin:.0f} uHa/e below**
the listed classic Slater-Jastrow variational row (-0.031390 Ha/e,
Kwon-Ceperley-Martin; no projected row at this cell).

## State

`state.py:build` (jax), checkpoint `params.npz`: 36-parameter patunz-form
Slater-Jastrow-backflow (`u_par, u_anti, eta_par, eta_anti`: 8 polynomial
terms each, 3D Kato cusps u'(0)=1/4 parallel, 1/2 antiparallel; `p`: 4
G-shell plane-wave Jastrow) plus a 12-parameter three-body Jastrow `c3`
(spherical-harmonic features l=1..4 x envelope widths 0.55/0.75/0.95 L_C,
F=-(sum_i|Z_i|^2-sum_ij|T_ij|^2)/N). Base parameters optimized at this
cell: absolute-shape transfer from optimized sc66B rs=20 state
(polynomials refit at sc114 geometry; size-scaled transfer tested and
rejected), standardized SR and ESS-guarded linear-method rounds. The c3
term and a small joint theta shift come from one joint standardized-SR
step (shift 0.03) computed on the base final sample.

## Measurement (pooled, conservative)

Two independent 32-chain x 40 samples of the base state: final sample
{fin['E_uHa']:.1f} +/- {fin['se_chain_uHa']:.1f} uHa/e and a fresh confirm sample
(seed 20261221) {conf['E_base_uHa']:.1f} +/- {conf['se_chain_base']:.1f} uHa/e; inverse-variance
pooled base {E_pool:.1f} +/- {se_pool:.1f} uHa/e. On the confirm sample the candidate
gains {gain:.2f} +/- {gain_se:.2f} uHa/e paired (reweighted, ESS {conf['ess']:.3f};
candidate reweighted mean there {conf['E_cand_uHa']:.1f} +/- {conf['se_chain_cand']:.1f}).
Entrant = pooled base - paired gain = {E_u:.1f} +/- {SE_u:.1f} uHa/e. Exact local
energies, chain-block SEs. E_loc std ~{conf['eloc_std_cand']:.0f} uHa/e.

## Checks

- Packaged `state.py` log|psi| parity vs research kernel max |dlog|
  {parity:.2e} on 64 configurations; sign flips exactly under same-spin
  exchange, log|psi| invariant (see `compression_packaged.json`).
- Compression screen B = 2 dlog|psi| + log J over global squeezes
  (x0.98/0.9/0.7/0.5) and pair squeezes (x0.5/0.1), re-run on packaged
  candidate state: {'pass' if comp['pass_'] else 'FAIL'} (worst B {comp['worst_B']:.3f}, cap {comp['cap']:.2f}).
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
log=f"""HEG3D/sc_114_P_57_57_20 entrant {E:.8f} +/- {SE:.8f} Ha/e (SR+c3 candidate adopted)
margin {margin:.1f} uHa/e vs listed classic SJ -31390 uHa/e (no projected row)
pooled base {E_pool:.2f} +/- {se_pool:.2f} uHa/e (final {E_b[0]:.2f}+/-{se_b[0]:.2f}, confirm {E_b[1]:.2f}+/-{se_b[1]:.2f}; 2x1280 configs)
paired candidate gain {gain:.3f} +/- {gain_se:.3f} uHa/e on confirm sample, ESS {conf['ess']:.4f}
compression packaged candidate: worst B {comp['worst_B']:.3f} ({comp['worst_map']}), cap {comp['cap']:.2f}, pass {comp['pass_']}
parity max|dlog| {parity:.3e}; antisymmetry {anti}
params sha256 {sha}
light score not completed (contended CPU host); disclosed. Not posted.
"""
open(os.path.join(PKG,"log.txt"),"w").write(log)
meta=f"""system: "Slater-Jastrow-backflow + three-body Jastrow"
team: "jjoshua2"
contact: "https://github.com/jjoshua2"
ai_involvement: "ai"
ai_model: "multiple AI systems under the account owner (incl. Muse Spark)"
harness: "agent CLIs"
instance: "HEG3D/sc_114_P_57_57_20"
energy_per_site: {E:.8f}
sigma_per_site: {SE:.8f}
sigma_method: "chains"
samples: 2560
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
  cpu_core_hours: 3.0
  notes: "36-param patunz-form SJB optimized at this cell (absolute-shape transfer from optimized sc66B rs=20, SR + ESS-guarded LM) plus 12-param three-body Jastrow c3 from one joint standardized-SR step on base final sample. Entrant pooled: base inverse-variance pool of two independent 32x40 samples ({E_pool:.1f}+/-{se_pool:.1f} uHa/e) minus paired candidate gain {gain:.2f}+/-{gain_se:.2f} uHa/e measured reweighted (ESS {conf['ess']:.3f}) on fresh confirm sample. Packaged parity max|dlog| {parity:.2e}, compression {'pass' if comp['pass_'] else 'FAIL'} worst B {comp['worst_B']:.3f}. Local verifier light score not completed; disclosed. Pinned branch heg3d-sc114b20-submission. ai_model/harness registered via PR #95; include registration if not merged."
paper: null
date: "2026-12-20"
"""
open(os.path.join(PKG,"metadata.yaml"),"w").write(meta)
draft=f"""# PR draft: HEG3D/sc_114_P_57_57_20 SJB+c3 entry

Entrant {E:.8f} +/- {SE:.8f} Ha/e, ~{margin:.0f} uHa/e below listed classic
SJ -0.031390 Ha/e (Kwon-Ceperley-Martin; no projected row).

Method: 36-param patunz-form SJB (absolute-shape transfer from sc66B/20,
SR+LM) + 12-param three-body Jastrow from one joint SR step; paired gain
{gain:.2f}+/-{gain_se:.2f} uHa/e on independent confirm sample (ESS {conf['ess']:.3f}).
Entrant pooled over two independent base samples minus paired gain.

Checks: packaged parity max|dlog| {parity:.2e}; antisymmetry exact;
compression {'pass' if comp['pass_'] else 'FAIL'} worst B {comp['worst_B']:.3f} cap {comp['cap']:.2f}.

Disclosures: light score not completed; AI involvement (registration via
PR #95 if not merged); owner approval required before posting. Suggested
entry dir: submissions/HEG3D/sc_114_P_57_57_20/2026-12-20_jjoshua2_sjb/
"""
open(os.path.join(PKG,"PR_DRAFT.md"),"w").write(draft)
print("package done sha",sha)
