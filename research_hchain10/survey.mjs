import fs from 'node:fs'; import path from 'node:path';
const T = await import('/workspace/hubbard/open-problems/scripts/targets.mjs');
const dir = '/workspace/hubbard/qmbl/data/Hchain/';
const files = fs.readdirSync(dir).filter(f => /^chain_10_O_/.test(f)).sort();
const out = [];
for (const f of files) {
  const inst = JSON.parse(fs.readFileSync(path.join(dir, f)));
  const t = T.targetOf ? T.targetOf(inst, () => inst.n_sites) : null;
  const vs = T.verifierSupport(inst);
  out.push({id: inst.instance_id, basis: inst.params?.basis, R: inst.params?.R, solved: T.isSolved(inst), supported: vs.supported, note: vs.note ?? vs.reason ?? '', target: t?.target?.energy, sigma: t?.target?.sigma, method: t?.target?.method, ref: t?.target?.reference, record: t?.record?.energy, record_type: t?.record?.bound_type});
}
console.log(JSON.stringify(out, null, 0).split('},{').join('},\n{'));
