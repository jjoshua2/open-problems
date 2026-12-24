// The AI models and harnesses an entry may name (agents.json, 2026-12-19): one list for CI
// (scripts/validate.mjs), for the README's AGENTS block (scripts/readme.mjs) and for the Arena on
// qmbl.org, which reads this file from its checkout of this repository (QMBL's
// scripts/open_problems.mjs) to rank AI agents. Each name maps to the other spellings older
// entries used, for example "Devin (Cognition AI)" for "Devin". A new entry writes the name itself
// (CI, from 2026-12-20); a new name, or a new spelling of an old entry, is added to agents.json in
// the same pull request, where the maintainers see it.
//
// No dependencies.
import fs from "node:fs";
import path from "node:path";

export const KINDS = { ai_model: "models", harness: "harnesses" };

// agents.json at the repository root, or null where it is missing.
export function loadAgents(root) {
  const file = path.join(root, "agents.json");
  if (!fs.existsSync(file)) return null;
  const a = JSON.parse(fs.readFileSync(file, "utf8"));
  for (const k of Object.values(KINDS))
    if (!a[k] || typeof a[k] !== "object" || Object.values(a[k]).some(v => !Array.isArray(v)))
      throw new Error(`${file}: "${k}" must map each name to a list of other spellings`);
  return a;
}

// A metadata.yaml value as its listed name: exact or any spelling, case aside; null where unlisted.
export function listedName(agents, field, value) {
  const want = String(value ?? "").trim().toLowerCase();
  for (const [name, other] of Object.entries(agents?.[KINDS[field]] ?? {}))
    if ([name, ...other].some(n => n.toLowerCase() === want)) return name;
  return null;
}
