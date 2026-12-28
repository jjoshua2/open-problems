// Tests of scripts/validate.mjs on throw-away copies of this repository.
//   node --test scripts/
import { test } from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import { spawnSync } from "node:child_process";
import os from "node:os";
import path from "node:path";
import { fileURLToPath } from "node:url";
import { parseYaml, validate, qmblIds, checkSchema } from "./validate.mjs";
import { legacyFramework, deterministicMetadata } from "./deterministic.mjs";
import { loadAgents, listedName } from "./agents.mjs";

const REPO = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const TEMPLATE = fs.readFileSync(path.join(REPO, "template/metadata.yaml"), "utf8");
const DIR = "submissions/J1J2/square_100_P_0.5/2026-10-08_example-lab_vit";
// QMBL's instance ids as validate() takes them: 16 sites at J2 = 0.5 is solved (it has an
// exact energy), 14x14 at J2 = 0.33 stands for an instance added to QMBL after the launch list.
const QMBL = {
  known: new Set(["J1J2/square_100_P_0.5", "J1J2/square_16_P_0.5", "J1J2/square_196_P_0.33"]),
  open: new Set(["J1J2/square_100_P_0.5", "J1J2/square_196_P_0.33"]),
};
const QMBL_DIR = process.env.QMBL_DIR ?? path.join(REPO, "..", "qmbl");

function repo() {
  const root = fs.mkdtempSync(path.join(os.tmpdir(), "op-validate-"));
  for (const p of ["schema", "targets", "template"]) fs.cpSync(path.join(REPO, p), path.join(root, p), { recursive: true });
  return root;
}
function entry(root, dir = DIR, meta = TEMPLATE, files = { "log.txt": "E/site -0.4975(4)\n" }) {
  fs.mkdirSync(path.join(root, dir), { recursive: true });
  fs.writeFileSync(path.join(root, dir, "metadata.yaml"), meta);
  fs.writeFileSync(path.join(root, dir, "README.md"), "# Example ViT on J1-J2 10x10\n\nA ViT with 4 layers, trained with SR for 20k steps.\n");
  for (const [k, v] of Object.entries(files)) fs.writeFileSync(path.join(root, dir, k), v);
}
const run = root => { try { return validate(root, QMBL); } finally { fs.rmSync(root, { recursive: true, force: true }); } };

test("the template as an entry passes", () => {
  const root = repo(); entry(root);
  const r = run(root);
  assert.deepEqual(r.errors, []);
  assert.equal(r.entries, 1);
});

test("the YAML subset", () => {
  const y = parseYaml('a: "x # y"  # comment\nb: 1.5e-3\nc:\n  d: null\n  e: true\nf:\ng: \'it\'\'s\'\n');
  assert.deepEqual(y, { a: "x # y", b: 0.0015, c: { d: null, e: true }, f: null, g: "it's" });
  assert.throws(() => parseYaml("a:\n\tb: 1\n"), /tabs/);
  assert.throws(() => parseYaml("a:\n  - 1\n"), /lists/);
  assert.throws(() => parseYaml("a: 1\na: 2\n"), /twice/);
  assert.throws(() => parseYaml("a: [1, 2]\n"), /plain subset/);
});

test("missing log, unknown field, wrong label, wrong instance", () => {
  const root = repo();
  entry(root, DIR, TEMPLATE.replace('ai_involvement: "human+ai"', 'ai_involvement: "mostly ai"').replace("date:", "colour: blue\ndate:"), {});
  const e = run(root).errors.join("\n");
  assert.match(e, /log\.txt or \*\.log\) is missing/);
  assert.match(e, /unknown field "colour"/);
  assert.match(e, /"mostly ai" is not one of ai, human\+ai, human/);

  const root3 = repo();
  entry(root3, "submissions/J1J2/square_7_P_0.5/2026-10-08_example-lab_vit", TEMPLATE.replace("J1J2/square_100_P_0.5", "J1J2/square_7_P_0.5"));
  assert.match(run(root3).errors.join("\n"), /square_7_P_0\.5 is not an instance of QMBL/);
});

test("a solved instance takes entries (2026-12-16)", () => {
  const root = repo();
  entry(root, "submissions/J1J2/square_16_P_0.5/2026-10-08_example-lab_vit", TEMPLATE.replace("J1J2/square_100_P_0.5", "J1J2/square_16_P_0.5"));
  assert.deepEqual(run(root).errors, []);
});

test("an instance added to QMBL after the launch list takes entries", () => {
  const root = repo();
  entry(root, "submissions/J1J2/square_196_P_0.33/2026-10-08_example-lab_vit", TEMPLATE.replace("J1J2/square_100_P_0.5", "J1J2/square_196_P_0.33"));
  assert.deepEqual(run(root).errors, []);
});

test("every launch target is still an instance of QMBL", { skip: !fs.existsSync(path.join(QMBL_DIR, "scripts/summary.mjs")) && "no QMBL checkout at QMBL_DIR" }, async () => {
  const ids = await qmblIds(QMBL_DIR);
  const launch = JSON.parse(fs.readFileSync(path.join(REPO, "targets/v1.json"), "utf8")).instances.map(i => i.instance_id);
  assert.deepEqual(launch.filter(id => !ids.known.has(id)), []);
});

test("contact is an email address or a GitHub profile link", () => {
  for (const c of ["someone@example.org", "https://github.com/someone"]) {
    const root = repo(); entry(root, DIR, TEMPLATE.replace('contact: "someone@example.org"', `contact: "${c}"`));
    assert.deepEqual(run(root).errors, [], c);
  }
  const root = repo(); entry(root, DIR, TEMPLATE.replace('contact: "someone@example.org"', 'contact: "ask the team"'));
  assert.match(run(root).errors.join("\n"), /contact: "ask the team" does not match/);
});

test("an error bar is asked for, not required", () => {
  const bare = TEMPLATE.split("\n").filter(l => !/^(sigma_per_site|sigma_method|samples):/.test(l)).join("\n");
  const root = repo(); entry(root, DIR, bare);
  assert.deepEqual(run(root).errors, []);
  const root2 = repo(); entry(root2, DIR, TEMPLATE.replace(/^sigma_method:.*\n/m, ""));
  assert.match(run(root2).errors.join("\n"), /sigma_method must say how it was estimated/);
});
test("AI model and harness, where an AI system was involved", () => {
  const root = repo(); entry(root, DIR, TEMPLATE.replace(/^harness:.*\n/m, ""));
  assert.match(run(root).errors.join("\n"), /ai_involvement is human\+ai, so harness must say which/);
  const human = TEMPLATE.replace('ai_involvement: "human+ai"', 'ai_involvement: "human"').replace(/^(ai_model|harness):.*\n/gm, "");
  const root2 = repo(); entry(root2, DIR, human);
  assert.deepEqual(run(root2).errors, []);
});
test("state formats of the verifier", () => {
  const fw = (name, entryPoint) => TEMPLATE.replace('framework: "flax"', `framework: "${name}"`)
    .replace('entry_point: "model.py:build_model"', `entry_point: ${entryPoint}`);
  for (const [name, ep] of [["torch", '"model.py:Net"'], ["jax", '"model.py:make"'], ["python", '"state.py:logpsi"'],
    ["julia", '"state.jl"'], ["c", '"build/libstate.so"'], ["mps", "null"]]) {
    const root = repo(); entry(root, DIR, fw(name, ep));
    assert.deepEqual(run(root).errors, [], name);
  }
  const bad = [[fw("julia", '"model.py:make"'), /entry_point for julia is file\.jl/],
    [fw("mps", '"model.py:build_model"'), /an mps state has no entry_point/],
    [fw("torch", '"model.py:Net"').replace(/checkpoint_url: .*\n/, "checkpoint_url: null\n"), /needs checkpoint_url/],
    [TEMPLATE.replace(/checkpoint_sha256: .*\n/, "checkpoint_sha256: null\n"), /go together/],
    [fw("torch", '"model.py:Net"').replace("kernel: null", 'kernel: "k.py:make"'), /kernel goes with a flax state only/]];
  for (const [meta, err] of bad) { const root = repo(); entry(root, DIR, meta); assert.match(run(root).errors.join("\n"), err); }
});
test("an adapter in the entry folder holds the entry point", () => {
  const meta = (fw, ep) => TEMPLATE.replace('framework: "flax"', `framework: "${fw}"`)
    .replace('entry_point: "model.py:build_model"', `entry_point: "${ep}"`).replace("adapter: null", 'adapter: "adapter.py"');
  const files = { "log.txt": "E/site -0.4975(4)\n", "adapter.py": "def build(path, instance): ...\n" };
  let root = repo(); entry(root, DIR, meta("python", "adapter.py:build"), files);
  assert.deepEqual(run(root).errors, []);
  root = repo(); entry(root, DIR, meta("python", "adapter.py:build"));
  assert.match(run(root).errors.join("\n"), /state\.adapter adapter\.py is not in the entry folder/);
  root = repo(); entry(root, DIR, meta("python", "model.py:build"), files);
  assert.match(run(root).errors.join("\n"), /with state\.adapter, state\.entry_point is adapter\.py:NAME/);
});

test("one live entry per system and instance", () => {
  const root = repo();
  entry(root);
  entry(root, DIR.replace("2026-10-08_example-lab_vit", "2026-10-09_example-lab_vit-2"), TEMPLATE.replace('date: "2026-10-08"', 'date: "2026-10-09"'));
  assert.match(run(root).errors.join("\n"), /already has an entry on J1J2\/square_100_P_0\.5/);
});

test("one checkpoint counts once per instance, whatever the system is called", () => {
  const root = repo();
  entry(root);
  entry(root, DIR.replace("2026-10-08_example-lab_vit", "2026-10-09_other-lab_vit"),
    TEMPLATE.replace('date: "2026-10-08"', 'date: "2026-10-09"').replace('system: "Example ViT"', 'system: "Renamed ViT"'));
  assert.match(run(root).errors.join("\n"), /the same checkpoint \(checkpoint_sha256\) is already entered on J1J2\/square_100_P_0\.5/);
});

test("deterministic states, dates, folder names, file size", () => {
  const root = repo();
  entry(root, DIR, TEMPLATE.replace('sigma_method: "blocking"', 'sigma_method: "deterministic"'));
  assert.match(run(root).errors.join("\n"), /a deterministic state has no sigma_per_site and no samples/);

  const root2 = repo();
  entry(root2, "submissions/J1J2/square_100_P_0.5/2026-10-08_Example Lab_ViT");
  assert.match(run(root2).errors.join("\n"), /folder name must be/);

  const root3 = repo();
  entry(root3, DIR, TEMPLATE, { "log.txt": "x", "state.msgpack": Buffer.alloc(5 * 1024 * 1024 + 1) });
  assert.match(run(root3).errors.join("\n"), /larger than 5 MB/);
});

test("results must belong to an entry", () => {
  const root = repo();
  entry(root);
  const res = "results/J1J2/square_100_P_0.5";
  fs.mkdirSync(path.join(root, res), { recursive: true });
  fs.writeFileSync(path.join(root, res, "2026-10-08_example-lab_vit.json"), JSON.stringify({ entry: DIR, instance_id: "J1J2/square_100_P_0.5" }));
  fs.writeFileSync(path.join(root, res, "2026-10-01_other_x.json"), JSON.stringify({ entry: "x", instance_id: "J1J2/square_100_P_0.5" }));
  const e = run(root).errors;
  assert.equal(e.length, 2, e.join("\n"));
  assert.match(e.join("\n"), /no entry submissions\/J1J2\/square_100_P_0\.5\/2026-10-01_other_x/);
});

test("AI model and harness as agents.json names them, from 2026-12-20", () => {
  const LIST = JSON.stringify({ models: { "Claude Opus 5.5": [], "Claude Fable 5.2": [], "Mistral Small 3.1": ["Mistral Small 3.1 (mistral-small-2503)"] }, harnesses: { "Claude Code": [], "own scripts": [] } });
  const dated = TEMPLATE.replace('date: "2026-10-08"', 'date: "2026-12-20"');
  const dir = DIR.replace("2026-10-08", "2026-12-20");
  const named = (model, harness) => dated.replace(/^ai_model:.*$/m, `ai_model: "${model}"`).replace(/^harness:.*$/m, `harness: "${harness}"`);
  const withList = meta => { const root = repo(); fs.writeFileSync(path.join(root, "agents.json"), LIST); entry(root, dir, meta); return run(root).errors.join("\n"); };
  assert.equal(withList(named("Claude Opus 5.5, Mistral Small 3.1", "Claude Code")), "");
  assert.match(withList(named("unknown", "Claude Code")), /ai_model "unknown" is not a name in agents\.json/);
  assert.match(withList(named("Claude Fable 5.2", "agent CLIs")), /harness "agent CLIs" is not a name in agents\.json; .* add it to agents\.json in this pull request/);
  assert.match(withList(named("Mistral Small 3.1 (mistral-small-2503)", "Claude Code")), /is not a name in agents\.json/, "another spelling is for older entries only");
  const root = repo(); entry(root, DIR, TEMPLATE);
  assert.deepEqual(run(root).errors, [], "an entry from before 2026-12-20 is not checked against the list");
});
test("a licence is required from 2026-12-11", () => {
  const dated = TEMPLATE.replace('date: "2026-10-08"', 'date: "2026-12-11"');
  const dir = DIR.replace("2026-10-08", "2026-12-11");
  const root = repo(); entry(root, dir, dated.replace(/^  licence:.*\n/m, ""));
  assert.match(run(root).errors.join("\n"), /state\.licence is missing/);
  const root2 = repo(); entry(root2, dir, dated);
  assert.deepEqual(run(root2).errors, []);
  const root3 = repo(); entry(root3, DIR, TEMPLATE.replace(/^  licence:.*\n/m, ""));
  assert.deepEqual(run(root3).errors, [], "an entry from before 2026-12-11 needs none");
  const root4 = repo(); entry(root4, dir, dated.replace('licence: "Apache-2.0"', 'licence: "free to use"'));
  assert.match(run(root4).errors.join("\n"), /licence: "free to use" does not match/);
});

test("agents.json: listed names, other spellings case aside, and its shape", () => {
  const a = loadAgents(REPO);
  assert.ok(a && Object.keys(a.models).length && Object.keys(a.harnesses).length);
  const t = { models: { "Claude Code": [] }, harnesses: { Devin: ["Devin (Cognition AI)"] } };
  assert.equal(listedName(t, "harness", " devin (cognition ai) "), "Devin");
  assert.equal(listedName(t, "harness", "Codex"), null);
  const root = fs.mkdtempSync(path.join(os.tmpdir(), "op-agents-"));
  fs.writeFileSync(path.join(root, "agents.json"), JSON.stringify({ models: { x: "y" }, harnesses: {} }));
  assert.throws(() => loadAgents(root), /must map each name to a list/);
  fs.rmSync(root, { recursive: true, force: true });
});

const DET = fs.readFileSync(path.join(REPO, "template/deterministic.metadata.yaml"), "utf8");
test("finite deterministic metadata: format only, no checkpoint, log or compute required", () => {
  const root = repo(); entry(root, DIR, DET, {});
  assert.deepEqual(run(root).errors, []);
});
test("legacy log and compute remain required", () => {
  const root = repo(); entry(root, DIR, TEMPLATE.replace(/compute:\n(?:  .*\n)+/, ""), {});
  const errors = run(root).errors.join("\n");
  assert.match(errors, /measurement log/);
  assert.match(errors, /"compute" is missing/);
});
test("finite deterministic malformed metadata is rejected", () => {
  const variants = [
    [DET.replace('sigma_method: "deterministic"', 'sigma_method: "blocking"'), /sigma_method required/],
    [DET.replace("sigma_per_site: null", "sigma_per_site: 0.01"), /no sigma/],
    [DET.replace("samples: null", "samples: 10"), /no sigma/],
    [DET.replace('runtime: "node"', 'runtime: "bash"'), /is not one of/],
    [DET.replace('script: "evaluate.mjs"', 'script: "../escape.mjs"'), /unsafe script/],
    [DET.replace('script: "evaluate.mjs"', 'script: "evaluate.py"'), /unsafe script/],
    [DET.replace('script: "evaluate.mjs"', 'script: "evaluate.mjs; echo x"'), /unsafe script/],
    [DET.replace("0123456789abcdef0123456789abcdef01234567", "main"), /full commit/],
    [DET.replace("0123456789abcdef0123456789abcdef01234567", "0123456789abcdef0123456789abcdef01234567/../escape"), /full commit/],
    [DET.replace("dimension: 10", "dimension: 0"), /below 1/],
    [DET.replace("dimension: 10", "dimension: 9007199254740992"), /positive integer dimension/],
    [DET.replace("decimal_places: 2", "decimal_places: 16"), /invalid decimal_places/],
    [DET.replace("decimal_places: 2", "decimal_places: 1"), /decimal grid/],
    [DET.replace('kind: "finite-variational"', 'kind: "exact"'), /is not one of/],
    [DET.replace('licence: "Apache-2.0"', 'licence: null'), /licence required/],
    [DET.replace("  deterministic:", '  build: "echo x"\n  deterministic:'), /forbidden: build/],
    [DET.replace("  deterministic:", '  entry_point: "state.py:logpsi"\n  deterministic:'), /forbidden: entry_point/],
    [DET.replace("  deterministic:", '  checkpoint_url: "https://example.org/a"\n  deterministic:'), /forbidden: checkpoint_url/],
    [DET.replace('energy_per_site: "-0.45"', 'energy_per_site: "1e999"'), /exact decimal string/],
    [DET.replace('energy_per_site: "-0.45"', 'energy_per_site: -0.450000000000000000000001'), /exact decimal string/],
    [DET.replace('energy_per_site: "-0.45"', 'energy_per_site: "-0.450000000000000000000001"'), /exact decimal string/],
    [DET.replace('energy_per_site: "-0.45"', 'energy_per_site: "9007199254740993.00"'), /exact decimal string/],
  ];
  for (const [meta, expect] of variants) {
    const root = repo(); entry(root, DIR, meta, {});
    assert.match(run(root).errors.join("\n"), expect, meta);
  }
});
test("deterministic format cannot publish even a forged verified result", () => {
  const root = repo(); entry(root, DIR, DET, {});
  const res = "results/J1J2/square_100_P_0.5";
  fs.mkdirSync(path.join(root, res), { recursive: true });
  fs.writeFileSync(path.join(root, res, "2026-10-08_example-lab_vit.json"), JSON.stringify({
    entry: DIR, instance_id: "J1J2/square_100_P_0.5", verified: true, energy_per_site: -0.45
  }));
  assert.match(run(root).errors.join("\n"), /deterministic publication is not enabled yet/);
});
test("a deterministic recipe cannot attach to a legacy framework", () => {
  const root = repo(); const block = DET.slice(DET.indexOf("  deterministic:"), DET.indexOf("\ndate:"));
  entry(root, DIR, TEMPLATE.replace("\ncompute:", "\n"+block+"\ncompute:"));
  assert.match(run(root).errors.join("\n"), /deterministic block on non-deterministic framework/);
});

test("prototype keys and inherited properties never qualify as metadata", () => {
  for (const key of ["__proto__", "constructor", "prototype"]) {
    assert.throws(() => parseYaml("state:\n  "+key+":\n    framework: deterministic\n"), /forbidden metadata key/);
    const root = repo();
    entry(root, DIR, DET.replace('  framework: "deterministic"', '  '+key+':\n    framework: "deterministic"'), {});
    assert.match(run(root).errors.join("\n"), /forbidden metadata key/);
  }
  const inherited = { state: Object.create({ framework: "deterministic" }) };
  const schema = { type: "object", required: ["framework"], properties: { framework: { type: "string" } }, additionalProperties: false };
  const errors = [];
  checkSchema(inherited.state, schema, "state", errors);
  assert.match(errors.join("\n"), /framework.*missing/);
  assert.equal(legacyFramework(inherited), false);
  assert.equal(legacyFramework({ state: Object.create({ framework: "python" }) }), false);
  assert.equal(legacyFramework(Object.create({ state: { framework: "python" } })), false);
  assert.equal(legacyFramework(JSON.parse('{"state":{"__proto__":{"framework":"python"}}}')), false);
  for (const framework of ["flax","torch","jax","julia","c","python","mps"]) assert.equal(legacyFramework({ state: { framework } }), true);
  for (const framework of [null,"","deterministic","other",123]) assert.equal(legacyFramework({ state: { framework } }), false);
});
test("exact deterministic decimal survives JSON and YAML, legacy remains numeric", () => {
  const m = parseYaml(DET);
  assert.equal(m.energy_per_site, "-0.45");
  for (const energy of ["-0.45","-0.450000000000000000000000","-4.5e-1"]) {
    const copy = JSON.parse(JSON.stringify({...m, energy_per_site:energy}));
    assert.deepEqual(deterministicMetadata(copy), [], energy);
  }
  for (const energy of ["-0.450000000000000000000001","9007199254740993.00","1e999",-0.45]) {
    const copy = JSON.parse(JSON.stringify({...m, energy_per_site:energy}));
    assert.match(deterministicMetadata(copy).join("\n"), /exact decimal string/);
  }
  const root = repo(); entry(root, DIR, TEMPLATE.replace("energy_per_site: -0.4975", 'energy_per_site: "-0.4975"'));
  assert.match(run(root).errors.join("\n"), /legacy energy_per_site must be a finite number/);
  assert.throws(() => parseYaml('state:\n  framework: deterministic\n  framework: python\n'), /given twice/);
});
test("deterministic legacy execution and publication paths fail closed", () => {
  const root = repo(); entry(root, DIR, DET, {});
  try {
    const verifier = path.join(root, "dummy-verifier");
    fs.mkdirSync(verifier); fs.writeFileSync(path.join(verifier, "op_verify.py"), "raise Exception('must not run')\n");
    const runChild = (exe, args, env = process.env) => spawnSync(exe, args, { cwd: root, env, encoding: "utf8" });
    const check = (r, expect) => { assert.equal(r.status, 2, r.stderr); assert.match(r.stderr, expect); };
    // The official entry recipe is never cloned or run, even with a legacy SECOND_TO request.
    check(runChild("bash", [path.join(REPO, "maintainer/remeasure.sh"), DIR, "missing-instance.json", "work"], {
      ...process.env, VERIFIER: verifier, SECOND_TO: "missing-score.json", SANDBOX: "0"
    }), /deterministic evaluation is not enabled/);
    assert.equal(fs.existsSync(path.join(root, "work")), false);
    for (const combined of ["none", "missing.json"]) {
      check(runChild(process.execPath, [path.join(REPO, "maintainer/publish.mjs"), DIR, combined]), /deterministic publication is not enabled/);
    }
    check(runChild(process.execPath, [path.join(REPO, "maintainer/add_second.mjs"), DIR, "missing.json"]), /deterministic publication is not enabled/);
    assert.equal(fs.existsSync(path.join(root, "results")), false);
    // Missing/unknown framework and parser mismatch attempts must not execute the legacy lane.
    const meta = path.join(root, DIR, "metadata.yaml");
    for (const candidate of [
      DET.replace('  framework: "deterministic"\n', ""),
      DET.replace('  framework: "deterministic"', '  framework: "unknown"'),
      DET.replace('  framework: "deterministic"', '  framework: "python\\n"'),
      DET.replace('  framework: "deterministic"', '  framework: "py\\u0000thon"'),
      DET.replace('  framework: "deterministic"', '  __proto__:\n    framework: "deterministic"'),
      DET.replace('  framework: "deterministic"', '  framework: "deterministic"\n  framework: "python"'),
    ]) {
      fs.writeFileSync(meta, candidate);
      const measured = runChild("bash", [path.join(REPO, "maintainer/remeasure.sh"), DIR, "missing-instance.json", "work"], {...process.env, VERIFIER: verifier});
      assert.notEqual(measured.status, 0);
      for (const script of ["publish.mjs", "add_second.mjs"]) {
        const result = runChild(process.execPath, [path.join(REPO, "maintainer", script), DIR, "none"]);
        assert.notEqual(result.status, 0);
      }
      assert.equal(fs.existsSync(path.join(root, "work")), false);
      assert.equal(fs.existsSync(path.join(root, "results")), false);
    }
    fs.rmSync(meta);
    check(runChild(process.execPath, [path.join(REPO, "maintainer/add_second.mjs"), DIR, "none"]), /missing or unsupported state.framework/);
  } finally { fs.rmSync(root, { recursive: true, force: true }); }
});
