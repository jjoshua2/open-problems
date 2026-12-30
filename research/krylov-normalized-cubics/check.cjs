"use strict";
// Check an independent run against frozen totals. No recomputation here.
const frozen = require('./results.json');
const {summarize} = require('./bench.cjs');
function validate(actual) {
  const ensure=(ok,key)=>{ if(!ok) throw Error('check failed: '+key); };
  const near=(a,b,key)=>ensure(Number.isFinite(a)&&Math.abs(a-b)<1e-8,key);
  ensure(actual.rows.length===14 && actual.checks.length===9,'panel');
  actual.rows.forEach((r,i)=>{
    const old=frozen.rows[i], id=r.id;
    ensure(id===old.id && r.dim===old.dim, id+' system');
    near(r.reference,old.reference,id+' reference');
    near(r.reference,r.second.reference,id+' restart');
    near(r.rows.K0.energy,r.second.parent,id+' parent');
    ensure(r.referenceResid<1e-9 && r.second.referenceResid<1e-9,id+' residual');
    for(const name of Object.keys(old.rows)) {
      near(r.rows[name].energy,old.rows[name].energy,id+' '+name);
      ensure(r.rows[name].energy>=r.reference-1e-8,id+' variational');
    }
    for(const key of ['bank','diag14'])
      near(r.width[key].energy,old.width[key].energy,id+' '+key);
    for(const key of ['baseline','candidate'])
      near(r.combined[key].energy,old.combined[key].energy,id+' '+key);
    near(r.gainPerSite,(r.rows.switch.energy-r.rows.cubic.energy)/r.N,id+' gain');
    near(r.fraction,r.gainPerSite*r.N/(r.rows.switch.energy-r.reference),id+' fraction');
    if(i>=4 && i<=9) for(const field of ['draws','extraDraws']) {
      ensure(r[field].length===8,field);
      r[field].forEach((d,j)=>{
        const prev=old[field][j];
        ensure(d.seed===prev.seed && d.n===4096,field+' draws');
        for(const key of ['cubic','sw']) near(d[key].energy,prev[key].energy,id+' '+field);
        near(d.gainPerSite,(d.sw.energy-d.cubic.energy)/r.N,field+' paired gain');
      });
    }
  });
  for(const c of actual.checks) {
    ensure(c.maxError<1e-8 && c.scaleError<1e-7,c.id+' local');
    const t=actual.rows.find(r=>r.id===c.id);
    near(c.energy,c.model.bounds?t.combined.candidate.energy:t.rows.cubic.energy,c.id+' replay');
  }
  const s=summarize(actual.rows);
  ensure(s.pass && s.transfer.beatsSwitch===6 && s.fittedWins===48,'primary result');
  return s;
}
if(require.main===module) {
  if(!process.argv[2]) throw Error('usage: node check.cjs replay.json');
  console.log(validate(JSON.parse(require('node:fs').readFileSync(process.argv[2],'utf8'))));
}
module.exports={validate};
