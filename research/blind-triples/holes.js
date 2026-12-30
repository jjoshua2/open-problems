"use strict";
const {build,cases}=require("./gas.js");
const fresh=[[2,10,25,8,[.62]],[3,14,32,6,[.23]],[3,38,10,4,[.32]]];
const larger=[[2,58,25,8,[1]],[3,66,8,6,[1]],[3,54,8,8,[.5,.375]],[2,50,25,8,[.25]],[3,14,80,10,cases[4][4]]];
function run(c){
  const {evaluate,screened,...spec}=build(...c.slice(0,4));
  const identity=screened(.35,true,true);
  return {...spec,identity,rows:c[4].map(rs=>({...screened(rs,true),leading:evaluate(rs).unit}))};
}
if(typeof module!=="undefined"){
  module.exports={fresh,larger,run};
  if(require.main===module) console.log(JSON.stringify([...fresh,...cases,...larger].map(run),null,2));
}
