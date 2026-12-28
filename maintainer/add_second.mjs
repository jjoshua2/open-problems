// Add the second measurement to an entry's result: results/<model>/<instance>/<entry>.json gets
// `second_measurement`, from the entry.json that remeasure.sh wrote with SECOND_TO set.
//
//   node maintainer/add_second.mjs <entry folder> <entry.json from remeasure.sh SECOND_TO=...> [--measured YYYY-MM-DD]
//
// --measured gives the day of the measurement when it is not today.
//
// An energy below a projected or extrapolated reference needs this measurement, with the verifier's
// second sampler and local-energy code (verifier v1.12, op_verify.py score --second), before any
// public claim. It is paired with one of the two measurements already in the result, and the pair
// must agree within 2.5 combined error bars (`claim_ready`). The listing rule is unchanged: `verified`,
// `flags` and the record mark still come from the two measurements publish.mjs combined.
import fs from "node:fs";
import path from "node:path";
import { parseYaml } from "../scripts/validate.mjs";
import { legacyFramework } from "../scripts/deterministic.mjs";

const argv = process.argv.slice(2);
const mi = argv.indexOf("--measured");
const measured = mi < 0 ? new Date().toISOString().slice(0, 10) : argv.splice(mi, 2)[1];
const [dir, combined] = argv;
if (!dir || !combined) {
  console.error("usage: node maintainer/add_second.mjs <entry folder> <entry.json> [--measured YYYY-MM-DD]");
  process.exit(2);
}
const rel = path.relative("submissions", path.resolve(dir)).split(path.sep);
if (rel.length !== 3 || rel[0].startsWith("..")) {
  console.error(`${dir}: not an entry folder submissions/<model>/<instance>/<entry>`);
  process.exit(2);
}
const metadata = path.join(dir, "metadata.yaml");
if (!fs.existsSync(metadata) || !legacyFramework(parseYaml(fs.readFileSync(metadata, "utf8")))) {
  console.error("deterministic publication is not enabled; missing or unsupported state.framework; no result was written"); process.exit(2);
}
const out = path.join("results", rel[0], rel[1], `${rel[2]}.json`);
if (!fs.existsSync(out)) { console.error(`no ${out}: publish the entry first (maintainer/publish.mjs)`); process.exit(2); }
const r = JSON.parse(fs.readFileSync(out, "utf8"));
const v = JSON.parse(fs.readFileSync(combined, "utf8"));
if (v.instance_id !== r.instance_id) { console.error(`instance mismatch: result ${r.instance_id}, measurement ${v.instance_id}`); process.exit(2); }
const second = (v.measurements ?? []).find(m => m.variant === "second");
const paired = (v.measurements ?? []).find(m => m.variant !== "second");
if (!v.second_sampler || !second || !paired) { console.error(`${combined}: not a pair of a first and a second-sampler measurement`); process.exit(2); }
if (!r.measurements.some(m => m.seed === paired.seed)) {
  console.error(`${combined}: its first measurement (seed ${paired.seed}) is none of ${out}'s (seeds ${r.measurements.map(m => m.seed).join(", ")})`);
  process.exit(2);
}
// A repeated second measurement replaces the one before, which is kept under `earlier`.
const before = r.second_measurement && r.second_measurement.seed !== second.seed ? r.second_measurement : null;
const earlier = before ? [...(before.earlier ?? []), (({ earlier, ...m }) => m)(before)] : r.second_measurement?.earlier;
r.second_measurement = {
  ...second,
  measured,
  paired_with_seed: paired.seed,
  agreement_sigmas: +v.agreement_sigmas.toFixed(3),
  claim_ready: Boolean(v.claim_ready),
  problems: v.problems ?? [],
  ...(earlier?.length ? { earlier } : {}),
};
fs.writeFileSync(out, JSON.stringify(r, null, 1) + "\n");
console.log(`${out}: second measurement ${second.energy_per_site} +- ${second.sigma_per_site} (seed ${second.seed}), ` +
  `${v.agreement_sigmas.toFixed(2)} sigma from seed ${paired.seed}, ${v.claim_ready ? "claim ready" : `NOT claim ready: ${(v.problems ?? []).join("; ")}`}`);
