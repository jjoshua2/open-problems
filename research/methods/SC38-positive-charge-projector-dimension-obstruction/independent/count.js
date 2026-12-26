function independent(){
let cube=[];for(let i of [-1,0,1])for(let j of [-1,0,1])for(let k of [-1,0,1])cube.push([i,j,k]);let n2=v=>v.reduce((s,x)=>s+x*x,0),core=cube.filter(v=>n2(v)<2),shell=cube.filter(v=>n2(v)>=2),F=cube.filter(v=>n2(v)<=2);
let H=Array.from({length:9},()=>new Map),visits=0;
function choose(i,left,r,x,y,z){if(left===0){let t=[x,y,z].join(',');H[r].set(t,(H[r].get(t)||0)+1);visits++;return;}if(shell.length-i<left)return;let v=shell[i];choose(i+1,left-1,r+(n2(v)===3),x+v[0],y+v[1],z+v[2]);choose(i+1,left,r,x,y,z);}
choose(0,12,0,0,0,0);
let exact=Array(17).fill(0n);for(let m=0;m<9;m++)for(let n=0;n<9;n++)for(let [p,c]of H[m]){let t=p.split(',').map(x=>-Number(x)).join(',');exact[m+n]+=BigInt(c)*BigInt(H[n].get(t)||0)}
let diffs=new Set(cube.flatMap(a=>cube.map(b=>a.map((v,i)=>v-b[i]).join(','))));diffs.delete('0,0,0');
let cum=0n,D=BigInt(diffs.size/2+1),rows=exact.map((e,r)=>{cum+=e;return {r,count:String(e),cumulative:String(cum),minD_signpaired:String((cum+D-1n)/D)}});
return {F:F.filter(v=>n2(v)===2).length,P:cube.filter(v=>n2(v)===3).length,F0:F.length,modes:diffs.size,rows,oneSpecies:H.map(x=>String([...x.values()].reduce((a,b)=>a+b,0))),visits,kinetic:2*F.reduce((s,v)=>s+n2(v),0)};
}