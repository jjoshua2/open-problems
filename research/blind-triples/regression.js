"use strict";
// Deterministic independent replay checks. These do not train any state.
const {build,test}=require("./gas.js"),{verify}=require("./screened.js");
const {predict}=require("./hubbard.js");
const check=(ok,msg)=>{if(!ok)throw new Error(msg);};
function regression(){
  let gasError=Math.max(...test(),verify()),identity=0;
  for(let dim of [2,3]){
    let a=[dim,dim===2?10:14,dim===2?4:3,dim===2?6:4];
    let x=build(...a),y=build(...a,false);
    identity=Math.max(identity,x.screened(.35,true,true),y.screened(.35,true,true));
    let p=x.screened(.35,true),q=y.screened(.35,true);
    for(let k of ["doubles","product","unit","opposite"])gasError=Math.max(gasError,Math.abs(p[k]-q[k]));
  }
  check(gasError<1e-9,"gas symmetries");
  let r=predict(4,3,3,[2,4,8]);
  let ref=require("./predictions.json").find(m=>m.L===4&&m.Y===3);
  let lattice=0;
  for(let [i,row] of r.results.entries())for(let k of ["parent","unit","opposite"])
    lattice=Math.max(lattice,Math.abs(row[k]-ref.results[i][k]));
  check(lattice<1e-9,"4x3");
  // Enumerate the square momentum classes without the many-body basis.
  const sq=x=>Math.min(x,4-x)**2;
  let occ=[],vir=[];
  for(let i=0;i<4;i++)for(let j=0;j<4;j++)(sq(i)+sq(j)<=1?occ:vir).push([i,j]);
  const classes=new Set();let pairs=0;
  for(let i of occ)for(let j of occ)for(let a of vir)for(let b of vir){
    if(i.some((x,k)=>(x+j[k]-a[k]-b[k])%4))continue;
    let choices=[];pairs++;
    for(let sx of [-1,1])for(let sy of [-1,1])for(let p of [0,1]){
      const f=z=>[(4+sx*z[p])%4,(4+sy*z[1-p])%4];
      for(let t of [[i,a,j,b],[j,b,i,a]])choices.push(t.flatMap(f).join());
    }
    classes.add(choices.sort()[0]);
  }
  check(classes.size===28,"4x4 class count");
  return {gasError,identity,lattice,pairs,classes:classes.size};
}
module.exports={regression};
if(require.main===module)console.log(JSON.stringify(regression(),null,2));
