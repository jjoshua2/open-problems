// Independent exact cluster-cover trace calibration; no dependencies.
function count(n,part,charges,spinful=false,w=3n){
 let z=0n,d=spinful?2*n:n;
 for(let s=0;s<2**d;s++){
  let occ=Array.from({length:d},(_,i)=>(s>>i)&1);
  if(occ.slice(0,n).reduce((a,b)=>a+b,0)!==charges[0])continue;
  if(spinful&&occ.slice(n).reduce((a,b)=>a+b,0)!==charges[1])continue;
  let p=1n;
  for(let [i,j] of part)for(let spin=0;spin<(spinful?2:1);spin++){
   let x=occ[spin*n+i]+occ[spin*n+j];
   p*=x===1?5n:4n*(x===2&&!spinful?w:1n);
  }
  z+=p;
 }
 return [z,4n**BigInt(part.length*(spinful?2:1))];
}
let n=0,controls=0;
const cyc=Array.from({length:5},(_,i)=>[[i,(i+1)%5],[(i+2)%5,(i+3)%5]]),path=[[[0,1],[2,3],[4,5]],[[1,2],[3,4],[5,6]]];
function conv(a,b){let z=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>z[i+j]+=x*y));return z;}
function coef(N,m,w){let a=[1n];for(let j=0;j<m;j++)a=conv(a,[4n,10n,4n*w]);for(let j=0;j<N-2*m;j++)a=conv(a,[1n,1n]);return a;}
for(let [N,p] of [[5,cyc],[7,path]])for(let e of p){let c=coef(N,e.length,3n);for(let k=0;k<=N;k++){if(count(N,e,[k])[0]!==c[k])throw Error("mismatch");n++;}}
for(let e of cyc){let c=coef(5,2,1n);for(let u=0;u<6;u++)for(let d=0;d<6;d++){if(count(5,e,[u,d],true)[0]!==c[u]*c[d])throw Error("mismatch");n++;}}
for(let e of [cyc[0],path[0]]){let N=2*e.length+1;if(count(N,e,[1])[0]===coef(N-1,e.length,3n)[1])throw Error("missing monomer");controls++;}
let load=e=>{let h={};for(let [i,j] of e.flat()){let k=[i,j].sort().join(",");h[k]=(h[k]||0)+1;}return Object.values(h);};if(new Set(load(cyc.slice(1))).size===1)throw Error("missing matching");controls++;
let z=count(5,cyc[0],[2]),z2=count(5,cyc[0],[2,1],true);
if(z[0]*4n!==z[1]*69n||z2[0]*2n!==z2[1]*159n)throw Error("targets");
// Direct site-major CAR in (1,1) sector.
const states=[3,9,6,12];let pc=n=>n.toString(2).replace(/0/g,"").length;let K=states.map(()=>states.map(()=>0));for(let [j,s] of states.entries())for(let [a,b] of [[0,2],[2,0],[1,3],[3,1]]){if((s>>b&1)&&!(s>>a&1)){let v=s^(1<<b),w=v^(1<<a),i=states.indexOf(w);K[i][j]+=(-1)**(pc(s&((1<<b)-1))+pc(v&((1<<a)-1)));}}
let expected=[[0,1,-1,0],[1,0,0,1],[-1,0,0,-1],[0,1,-1,0]];if(JSON.stringify(K)!==JSON.stringify(expected))throw Error("CAR");
console.log(JSON.stringify({checks:n,controls,z:z.map(String),z2:z2.map(String),CAR:K,C5Coefficients:coef(5,2,3n).map(String)}));
