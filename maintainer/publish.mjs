// Turn an entry into results/<model>/<instance>/<entry>.json, the file qmbl.org reads.
//
//   node maintainer/publish.mjs <entry folder> <entry.json from op_verify.py combine> [pull request URL] [--licence <SPDX id>]
//
// The result carries what the page shows (system, team, AI label, re-measured energy, compute,
// links) so the site needs no YAML. The page recomputes the gap against the live target on every
// build; gap_at_measurement and new_record_at_measurement record what held on the day.
// The listed energy is the entrant's own (metadata.yaml), as on every QMBL row (QMBL RULES.md 8.3;
// 2026-12-11). QMBL's combined re-measurement admits it and is kept as `remeasured`: the entry is
// flagged when the submitted energy lies more than AGREE_SIGMAS combined error bars below it. A
// submitted energy above QMBL's only costs the entrant, so it is not flagged.
// Every entry is listed (2026-10-12). One that did not verify carries the problems from
// entry.json as its flags: it takes no record mark and does not count in its system's score.
//
// QMBL keeps a copy of every checkpoint, so the entry stays checkable if the download disappears
// (QMBL RULES.md section 8.3; 2026-12-10): the file is downloaded, checked against
// checkpoint_sha256 and uploaded as an asset of release v1 of quantum-many-body-leaderboard/checkpoints
// (gh, logged in with write access there). It is copied only under a licence: state.licence, or for
// an entry from before that field (2026-12-11) --licence, read from the code's repository.
// --checkpoint-file reads the copy remeasure.sh downloaded instead of downloading again (Zenodo refuses
// Node's own requests, 2026-12-21); it is checked against checkpoint_sha256 all the same.
import { execFileSync } from "node:child_process";
import crypto from "node:crypto";
import fs from "node:fs";
import os from "node:os";
import path from "node:path";
import { parseYaml } from "../scripts/validate.mjs";
import { legacyFramework } from "../scripts/deterministic.mjs";

const AGREE_SIGMAS = 2.5;
const RECORD_SIGMAS = 2;
const DETERMINISTIC_RTOL = 1e-9;
const CHECKPOINTS = { repo: "quantum-many-body-leaderboard/checkpoints", tag: "v1" };
const argv = process.argv.slice(2);
const li = argv.indexOf("--licence");
const licenceArg = li < 0 ? null : argv.splice(li, 2)[1];
const ci = argv.indexOf("--checkpoint-file");
const checkpointFile = ci < 0 ? null : argv.splice(ci, 2)[1];
const vi = argv.indexOf("--verification");
const verification = vi < 0 ? null : argv.splice(vi, 2)[1];
const ii = argv.indexOf("--instance-file");
const instanceFile = ii < 0 ? null : argv.splice(ii, 2)[1];
const [dir, combined, pr] = argv;
if (!dir || !combined) {
  console.error("usage: node maintainer/publish.mjs <entry folder> <entry.json | none> [pull request URL] [--licence <SPDX id>]" +
    " [--checkpoint-file <the checkpoint remeasure.sh downloaded>] [--verification \"spot check\"]" +
    " [--instance-file <QMBL data/<model>/<instance>.json, with none>]");
  process.exit(2);
}
const rel = path.relative("submissions", path.resolve(dir)).split(path.sep);
if (rel.length !== 3 || rel[0].startsWith("..")) {
  console.error(`${dir}: not an entry folder submissions/<model>/<instance>/<entry>`);
  process.exit(2);
}
const meta = parseYaml(fs.readFileSync(path.join(dir, "metadata.yaml"), "utf8"));
if (!legacyFramework(meta)) {
  console.error("deterministic publication is not enabled; missing or unsupported state.framework; no result was written"); process.exit(2);
}
// "none" (2026-12-23): an entry of a submitter whose spot check passed, not measured itself. It is listed verified,
// with no re-measurement; its target, gap and record mark come from the submitted energy against the live target of
// the QMBL instance file, by the verifier's rule (qrec_verify/instance.py target(): the exact ground-state energy where
// one exists, else the lowest unflagged variational energy), as op_verify.py combine does for a measured entry.
const unmeasured = combined === "none";
if (unmeasured && (verification == null || instanceFile == null)) {
  console.error("an entry without a measurement needs --verification and --instance-file"); process.exit(2);
}
const SPIN = new Set(["Heisenberg", "J1J2", "TFIsing", "ShastrySutherland"]);
const divisor = i => i.model === "TFIsing" ? i.n_sites : SPIN.has(i.model) ? 4 * i.n_sites : i.model === "Impurity" ? 1 : i.n_sites;
function liveTarget(i) {
  const ok = r => !r.defect;
  const exact = i.rows.filter(r => ok(r) && r.bound_type === "exact" && !r.sector).sort((a, b) => (a.sigma ?? 0) - (b.sigma ?? 0) || a.energy - b.energy)[0];
  const t = exact ?? i.rows.filter(r => ok(r) && r.bound_type === "variational").sort((a, b) => a.energy - b.energy)[0];
  if (!t) return null;
  const d = divisor(i);
  return { energy_per_site: t.energy / d, sigma_per_site: t.sigma ? t.sigma / d : null, method: t.method ?? null, reference: t.reference ?? null };
}
const v = unmeasured ? (() => {
  const inst = JSON.parse(fs.readFileSync(instanceFile, "utf8"));
  if (inst.instance_id !== `${rel[0]}/${rel[1]}`) { console.error(`${instanceFile} is ${inst.instance_id}`); process.exit(2); }
  return { instance_id: inst.instance_id, verified: true, measurements: [], target: liveTarget(inst) };
})() : JSON.parse(fs.readFileSync(combined, "utf8"));
const id = `${rel[0]}/${rel[1]}`;
if (v.instance_id !== id || meta.instance !== id) {
  console.error(`instance mismatch: folder ${id}, metadata ${meta.instance}, measurement ${v.instance_id}`);
  process.exit(2);
}
const licence = meta.state.licence ?? licenceArg;
let copy = null;
if (meta.state.checkpoint_url != null) {
  if (licence == null) {
    console.error(`${dir}: no state.licence; read the licence in the code's repository and pass --licence <SPDX id>`);
    process.exit(2);
  }
  let bytes;
  if (checkpointFile) bytes = fs.readFileSync(checkpointFile);
  else {
    const res = await fetch(meta.state.checkpoint_url);
    if (!res.ok) { console.error(`checkpoint download: HTTP ${res.status} for ${meta.state.checkpoint_url}`); process.exit(1); }
    bytes = Buffer.from(await res.arrayBuffer());
  }
  const sha = crypto.createHash("sha256").update(bytes).digest("hex");
  if (sha !== meta.state.checkpoint_sha256.toLowerCase()) {
    console.error(`checkpoint SHA-256 ${sha}, metadata.yaml says ${meta.state.checkpoint_sha256}`);
    process.exit(1);
  }
  const ext = path.extname(new URL(meta.state.checkpoint_url).pathname);
  const name = `${rel.join("_")}${ext}`;
  const tmp = fs.mkdtempSync(path.join(os.tmpdir(), "op-publish-"));
  fs.writeFileSync(path.join(tmp, name), bytes);
  const have = execFileSync("gh", ["release", "view", CHECKPOINTS.tag, "--repo", CHECKPOINTS.repo, "--json", "assets", "--jq", ".assets[].name"], { encoding: "utf8" }).split("\n");
  if (!have.includes(name)) execFileSync("gh", ["release", "upload", CHECKPOINTS.tag, path.join(tmp, name), "--repo", CHECKPOINTS.repo], { stdio: "inherit" });
  fs.rmSync(tmp, { recursive: true, force: true });
  copy = `https://github.com/${CHECKPOINTS.repo}/releases/download/${CHECKPOINTS.tag}/${name}`;
  const back = await fetch(copy);
  const backSha = back.ok ? crypto.createHash("sha256").update(Buffer.from(await back.arrayBuffer())).digest("hex") : null;
  if (backSha !== sha) { console.error(`the copy at ${copy} does not match (HTTP ${back.status}, SHA-256 ${backSha})`); process.exit(1); }
}
const E = meta.energy_per_site, S = meta.sigma_per_site ?? null, t = v.target;
const scale = Math.hypot(S ?? 0, v.sigma_per_site ?? 0);
// No error bar on either side (a deterministic state, e.g. an MPS contracted exactly, 2026-12-21): the two energies
// agree when they differ only by the rounding of the printed value.
const agreement = unmeasured ? null : scale > 0 ? Math.abs(E - v.energy_per_site) / scale
  : Math.abs(E - v.energy_per_site) <= DETERMINISTIC_RTOL * Math.abs(E) ? 0 : Infinity;
const flags = v.verified ? [] : [...(v.problems ?? ["did not verify"])];
if (!unmeasured && E < v.energy_per_site && !(agreement <= AGREE_SIGMAS))
  flags.push(`the submitted energy ${E} lies ${agreement.toFixed(2)} combined error bars below QMBL's re-measurement ${v.energy_per_site} (at most ${AGREE_SIGMAS})`);
const gap = t ? (E - t.energy_per_site) / Math.abs(t.energy_per_site) : null;
const record = !flags.length && (t ? t.energy_per_site - E > RECORD_SIGMAS * Math.hypot(S ?? 0, t.sigma_per_site ?? 0) : v.new_record ?? null);
const result = {
  entry: `submissions/${rel.join("/")}`,
  instance_id: id,
  system: meta.system,
  team: meta.team,
  ai_involvement: meta.ai_involvement,
  ai_model: meta.ai_model ?? null,
  harness: meta.harness ?? null,
  energy_per_site: E,
  sigma_per_site: S,
  remeasured: unmeasured ? null : { energy_per_site: v.energy_per_site, sigma_per_site: v.sigma_per_site, agreement_sigmas: +agreement.toFixed(3) },
  measured: unmeasured ? null : new Date().toISOString().slice(0, 10),
  verifier: v.verifier ?? null,
  target_at_measurement: t ?? null,
  gap_at_measurement: gap,
  new_record_at_measurement: record,
  verified: Boolean(v.verified) && !flags.length,
  ...(verification ? { verification } : {}),
  flags,
  measurements: v.measurements,
  compute: meta.compute,
  licence,
  links: { code: meta.state.code_url, checkpoint: meta.state.checkpoint_url, checkpoint_copy: copy, paper: meta.paper ?? null, pr: pr ?? null },
};
const out = path.join("results", rel[0], rel[1], `${rel[2]}.json`);
fs.mkdirSync(path.dirname(out), { recursive: true });
fs.writeFileSync(out, JSON.stringify(result, null, 1) + "\n");
console.log(`${out}: ${meta.system} on ${id}, E/site ${E} +- ${S}` +
  (unmeasured ? `, not measured (${verification})` : ` (QMBL ${v.energy_per_site} +- ${v.sigma_per_site}, ${agreement.toFixed(2)} sigma)`) +
  (gap == null ? "" : `, gap ${(100 * gap).toFixed(4)} %`) + (record ? ", NEW RECORD" : "") +
  (flags.length ? `, FLAGGED:\n- ${flags.join("\n- ")}` : ""));
