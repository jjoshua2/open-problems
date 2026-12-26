import { isSolved, verifierSupport, targetOf, loadQmbl } from "/workspace/hubbard/open-problems/scripts/targets.mjs";
const { instances, perSiteDivisor } = await loadQmbl("/workspace/hubbard/qmbl");
const out = [];
for (const inst of instances) {
  if (inst.model !== "Hchain") continue;
  const vs = verifierSupport(inst);
  const t = targetOf(inst, perSiteDivisor);
  const unflagged = inst.rows.filter(r => !r.defect);
  const vars = unflagged.filter(r => r.bound_type === "variational").sort((a,b)=>a.energy-b.energy);
  const best = vars[0];
  out.push({ id: inst.id, n: inst.n_sites, basis: inst.params?.basis ?? "none", R: inst.params?.R, solved: isSolved(inst), supported: vs.supported, reason: vs.reason ?? "", note: vs.note ?? "",
    listed: best ? best.energy : null, listed_method: best ? best.method : null, listed_ref: best ? best.reference : null, listed_sigma: best ? best.sigma ?? null : null,
    nvar: vars.length, methods: [...new Set(vars.map(r=>r.method))].join("|"),
    target: t?.target ?? t });
}
console.log(JSON.stringify(out, null, 0));
