"use strict";
// Post-score only. Nothing here is imported by the predictors.
function audit(files) {
  const check=(v,label)=>{if(!v)throw new Error(label);};
  const data=k=>JSON.parse(files[k+".json"]), tol=1e-7;
  const hub=data("predictions"),refs=data("references"),gas=data("gas-results");
  const old=data("screened-results"),holes=data("holes-results");
  const bars=new Map(files["targets.csv"].trim().split("\n").slice(1).map(s=>{
    let [key,e,de,p,dp,pr,head]=s.trim().split(",");
    check(/^[0-9a-f]{40}$/.test(head)&&de>0&&dp>0,"bad target");
    return [key,{e:+e,de:+de,p:+p,dp:+dp,pr}];
  }));
  const hrows=[["shape","n_up","n_down","U","trial","sample","parent_t","unit_t","reversed_t",
    "gain_per_site_t","sector_reference_t","sector_gap_closed_pct","pass"]];
  const grows=[["instance","sample","R","gap","triples","doubles","product","unit","opposite","leading",
    "gain_doubles_uHa_e","gain_product_uHa_e","gain_leading_uHa_e","pass_both","listed","listed_se",
    "parent_clears_listed","unit_clears_listed","pending_pr","pending","pending_se","unit_clears_pending"]];
  const stats={hubbardFresh:0,hubbardControl:0,leading:0,transferMean:0,prospective:0,
    gas2D:0,gas3D:0,leadingBetter:0,leadingTied:0,leadingWorse:0,listedParent:0,listedUnit:0,listedProduct:0,listedLeading:0,
    pendingUnit:0,additionalListed:0};
  for(let r of hub){
    check(r.err<1e-9&&r.sym<1e-10&&r.N===r.L*r.Y,"geometry");
    if(r.N===16)check(r.pairOrbits===28,"pair symmetry");
    for(let z of r.results){
      let ref=refs.find(x=>x.L===r.L&&x.Y===r.Y&&x.n===r.n&&x.U===z.U);
      let e=ref.checks.at(-1).e;
      check(Math.abs(ref.checks.at(-2).e-e)<1e-8&&Math.min(z.unit,z.parent)>e-1e-8,"sector reference");
      let known=r.N===16&&[2,4,8].includes(z.U), ok=z.gainPerSite>tol;
      check(Math.abs(z.gainPerSite-(z.parent-z.unit)/r.N)<1e-12&&z.opposite>z.parent,"lattice sign");
      if(z.name==="J+pairs"&&ok)stats[known?"hubbardControl":"hubbardFresh"]++;
      hrows.push([r.L+"x"+r.Y,r.n,r.n,z.U,z.name,known?"control":"new",z.parent,z.unit,z.opposite,
        z.gainPerSite,e,100*(z.parent-z.unit)/(z.parent-e),ok]);
    }
  }
  check(hrows.length===29&&refs.length===14,"lattice rows");
  check(Math.max(...gas.checks,old.check)<1e-9,"grouping");
  check(old.recovery[0].triples===0&&old.recovery[0].error,"missing empty sector");
  for(let [i,r] of gas.cases.entries()){
    for(let z of r.rows){
      let s=old.cases[i].rows.find(t=>t.rs===z.rs);
      check(z.opposite>z.parent&&Math.abs(s.doubles-z.parent)<1e-10,"matched gas");
      stats.leading+=Number(z.gain>tol);
      stats.transferMean+=Number(s.increment>tol);
    }
  }
  const seen=new Set(),all=new Set();
  for(let [i,r] of holes.entries()){
    check(r.identity<1e-9&&r.triples>0,"bare path identity");
    for(let z of r.rows){
      let k="HEG"+r.dim+"D/"+(r.dim===2?"square":"sc")+"_"+r.N+"_P_"+r.N/2+"_"+r.N/2+"_"+z.rs;
      let sample=i<3?"fresh":i<=8?"reuse":i===13?"sensitivity":(i<11||(i===11&&z.rs===.5))?"extension":"recovery";
      let b=bars.get(k),pass=Math.min(z.increment,z.gain)>tol;
      let delta=z.leading-z.unit;
      let clears=(x,e,se)=>e-x>3*se+tol;
      let cp=b&&clears(z.doubles,b.e,b.de),cu=b&&clears(z.unit,b.e,b.de),pu=b&&clears(z.unit,b.p,b.dp);
      check(z.opposite>z.product&&z.residual<1e-9&&Math.abs(z.increment-z.product+z.unit)<1e-10&&
            Math.abs(z.gain-z.doubles+z.unit)<1e-10,"screened sign or normalization");
      if(sample==="reuse"){
        const a=gas.cases[i-3].rows.find(t=>t.rs===z.rs);
        check(Math.abs(a.unit-z.leading)<1e-10&&Math.abs(a.parent-z.doubles)<1e-10,"changed baseline");
      }
      if(sample!=="sensitivity"){
        check(!all.has(k),"duplicate "+k);all.add(k);
        if(pass)stats[r.dim===2?"gas2D":"gas3D"]++;
        if(pass&&(sample==="fresh"||sample==="extension"))stats.prospective++;
        stats[delta>tol?"leadingWorse":delta< -tol?"leadingBetter":"leadingTied"]++;
        if(b){
          seen.add(k);
          stats.listedParent+=Number(cp);stats.listedUnit+=Number(cu);
          stats.listedLeading+=Number(clears(z.leading,b.e,b.de));
          stats.listedProduct+=Number(clears(z.product,b.e,b.de));
          stats.additionalListed+=Number(cu&&!cp);stats.pendingUnit+=Number(pu);
        }
      }
      grows.push([k,sample,r.R,r.cut,r.triples,z.doubles,z.product,z.unit,z.opposite,z.leading,
        z.gain*1e6,z.increment*1e6,delta*1e6,pass,b?.e,b?.de,cp,cu,b?.pr,b?.p,b?.dp,pu]);
    }
  }
  check(all.size===25&&seen.size===18&&bars.size===18&&grows.length===33,"gas scope");
  return {stats,hrows,grows};
}
function csv(table){return table.map(x=>x.join(",")).join("\n")+"\n";}
module.exports={audit,csv};
if(require.main===module){
  const fs=require("node:fs"),path=require("node:path");
  let files={};
  for(let k of ["predictions.json","references.json","gas-results.json","screened-results.json","holes-results.json","targets.csv"])
    files[k]=fs.readFileSync(path.join(__dirname,k),"utf8");
  const {stats,hrows,grows}=audit(files);
  for(let [k,rows] of [["hubbard.csv",hrows],["comparison.csv",grows]]){
    if(csv(rows)!==fs.readFileSync(path.join(__dirname,k),"utf8").replace(/\r\n/g,"\n"))throw Error("table mismatch "+k);
  }
  console.log(stats);
}
