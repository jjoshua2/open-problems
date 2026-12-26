function check(input,M=24){
const S=10000000000n, G=3n, floor=(a,b)=>{if(b<=0n)throw Error("den");return a>=0n?a/b:-((-a+b-1n)/b)},ceil=(a,b)=>-floor(-a,b);
if(M<8)throw Error("tail domain");let L=12,N=2,masks=[];for(let x=0;x<1<<L;x++)if(x.toString(2).replace(/0/g,"").length===N)masks.push(x);let n=masks.length,A=masks.map(x=>{let a=[];for(let i=0;i<L-1;i++)if(((x>>i)^(x>>(i+1)))&1)a.push([masks.indexOf(x^(3<<i)),i,i+1]);return a});let adj=Array.from({length:n*n},(_,k)=>A[Math.floor(k/n)].map(([l,a,b])=>[l*n+k%n,a,b]).concat(A[k%n].map(([l,a,b])=>[Math.floor(k/n)*n+l,a,b])));
let d=adj.map((_,k)=>-2n*BigInt((masks[Math.floor(k/n)]&masks[k%n]).toString(2).replace(/0/g,"").length));
let q=input.q.map(BigInt),p=input.p.map(BigInt);if(q.length!==adj.length||p.length!==adj.length||q.some(x=>x<=0n)||p.some(x=>x<=0n))throw Error("witness");
let cap=Array(q.length*L).fill(0n),V=Array(q.length).fill(0n),seen=new Set(),pivots=0,margin=null,bad=0;
function test(B,D,parity){let z=floor(B*BigInt(M+1),2n)-D; if(z<=0n)return false;for(let i=M;i>=0;i--){let diag=floor(B*BigInt(2*i+1),2n)+G*S*BigInt(1-parity*(-1)**i)/4n-D;z=diag-ceil(B*B*BigInt(i+1),2n*z);pivots++;if(margin===null||z<margin)margin=z;if(z<=0n)return false}return true}
for(let row of input.edges){let [k,l,i,j,b,z]=row;if(!Number.isSafeInteger(b)||!Number.isSafeInteger(z)||b<=0||z<0||k>=l||!adj[k]?.some(a=>a[0]===l&&a[1]===i&&a[2]===j)||seen.has(k+":"+l))throw Error("edge");seen.add(k+":"+l);let B=BigInt(b),D=BigInt(z);for(let [u,v] of [[k,l],[l,k]]){cap[L*u+i]+=B*q[v];cap[L*u+j]+=B*q[v];V[u]+=floor(D*q[v],q[u])}for(let parity of [1,-1])if(!test(B,D,parity))bad++}
let expected=adj.reduce((h,a)=>h+a.length,0)/2;if(seen.size!==expected)throw Error("missing edge");
let cmin=null;for(let k=0;k<q.length;k++)for(let i=0;i<L;i++){let r=S*q[k]-cap[L*k+i];if(r<0n)throw Error("capacity");if(cmin===null||r<cmin)cmin=r}
let lo=null,hi=null,min=null,max=null;
for(let k=0;k<q.length;k++){let sum=adj[k].reduce((h,[l])=>h+q[l],0n),baseL=d[k]*S-ceil(sum*S,q[k]),baseU=d[k]*S-floor(sum*S,q[k]);if(lo===null||baseL<lo)lo=baseL;if(hi===null||baseU>hi)hi=baseU;
 let s=adj[k].reduce((h,[l])=>h+p[l],0n),row=floor((4n-G)*d[k]*S,4n)+V[k]-ceil((4n-G)*s*S,4n*p[k]);if(min===null||row<min)min=row;if(max===null||row>max)max=row;}
let lower=-4n*S+floor(G*lo,4n)+min;return {M,states:q.length,edges:seen.size,capacityRows:cap.length,minCapacity:String(cmin),pivots,minPivot:String(margin),bad,base:[String(lo),String(hi)],effective:[String(min),String(max)],lower:bad?null:String(lower)};
}
const fs=require('fs');let I=JSON.parse(fs.readFileSync(process.argv[2]));I.edges=process.argv.slice(3).flatMap(x=>JSON.parse(fs.readFileSync(x)));let boosted={...I,edges:I.edges.map(r=>[...r.slice(0,5),r[5]+10000])};let controls={boostedDelta1e6:check(boosted,8)};for(let [name,m] of [["capacity",{...I,edges:I.edges.map((r,k)=>k===0?[...r.slice(0,4),r[4]*100,...r.slice(5)]:r)}],["missing",{...I,edges:I.edges.slice(1)}]]){try{check(m,8);controls[name]="unexpected pass"}catch(e){controls[name]=String(e)}}console.log(JSON.stringify(controls,null,2));
