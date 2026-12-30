"use strict";
const {build,cases}=require("./gas.js");
const fresh=[[2,10,25,8,[.62]],[3,14,32,6,[.23]],[3,38,10,4,[.32]]];
function run(c){
  const {evaluate,screened,...spec}=build(...c.slice(0,4));
  const identity=screened(.35,true,true);
  return {...spec,identity,rows:c[4].map(rs=>({...screened(rs,true),leading:evaluate(rs).unit}))};
}
if(typeof module!=="undefined"){
  module.exports={fresh,run};
  if(require.main===module) console.log(JSON.stringify([...fresh,...cases].map(run),null,2));
}
