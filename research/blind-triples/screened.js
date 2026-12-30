"use strict";
const {build,cases}=require("./gas.js");
const more=[...cases,[2,50,25,6,[.25]],[3,14,80,10,cases[4][4]]];
function recovery(c){
  let {evaluate,screened,...spec}=build(...c.slice(0,4));
  if(spec.triples===0) return {...spec,rs:c[4],error:"empty triples sector"};
  return {...spec,screened:screened(c[4]),leading:evaluate(c[4])};
}
function recoveryTests(){
  return [[3,54,8,4,.375],[3,54,8,8,.375],[2,50,25,8,.25]].map(recovery);
}
function motion(c){
  const {evaluate,screened,...spec}=build(...c.slice(0,4));
  return {...spec,rows:c[4].map(rs=>screened(rs))};
}
function verify(){
  let err=0;
  for(let dim of [2,3]){
    const a=[dim,dim===2?10:14,dim===2?4:3,dim===2?6:4];
    let r=build(...a).screened(.35),s=build(...a,false).screened(.35);
    for(let k of ["doubles","product","unit","opposite"])err=Math.max(err,Math.abs(r[k]-s[k]));
  }
  if(err>1e-9)throw Error("screened symmetry");
  return err;
}
if(typeof module!=="undefined"){
  module.exports={motion,more,verify};
  if(require.main===module) console.log(JSON.stringify({check:verify(),cases:more.map(motion),recovery:recoveryTests()},null,2));
}
