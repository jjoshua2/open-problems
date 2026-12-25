// Standalone independent weighted walk census (Node JS).
// Number exact since B! (2d)^B <2^53 for each checked case and multinomial division exact.
const fs=require('fs');
const rows=fs.readFileSync(process.argv[2]||"count.log","utf8").trim().split("\n").map(l=>l.split(" ").map(Number));
const result=[];
for(const [d,B,expect,fact] of rows){
  const z=2*d,delta=[];
  for(let i=0;i<d;i++)delta.push(32**i,-(32**i));
  const occ=new Uint8Array(32**d*z);
  let x0=0;for(let i=0;i<d;i++)x0+=16*32**i;
  let f=1;for(let i=1;i<=B;i++)f*=i;
  if(f!==fact||!Number.isSafeInteger(fact*z**B))throw Error("bound");
  let total=0;
  function rec(n,x,q){
    if(n===B){total+=q;return;}
    for(let k=0;k<z;k++){
      const e=x*z+k,c=++occ[e];
      rec(n+1,x+delta[k],q/c);
      occ[e]--;
    }
  }
  rec(0,x0,fact);
  if(total!==expect||!Number.isSafeInteger(total))throw Error("mismatch "+d+" "+B);
  result.push([d,B,total,fact]);
}
if(result.length!==31)throw Error("bad count");
console.log(JSON.stringify(result));console.log("Independent complete weighted walk count PASS");
