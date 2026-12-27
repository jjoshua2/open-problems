
// Self-contained JS replay pseudocode in executable form. All arithmetic furnishing bounds BigInt.
const L=7,h=4,A=9n,B=8n,M=1<<L,pop=Array.from({length:M},(_,i)=>i.toString(2).replace(/0/g,"").length);
function calc(hole=-1,aligned=false){let dp=null,gd=null;for(let x=0;x<L;x++){let w=[],a=[];for(let s=0;s<M;s++){let t=1n,v=0;for(let y=0;y<L-1;y++){let eq=(((s>>y)^(s>>(y+1)))&1)===0;v+=+eq;let incident=hole===x*L+y||hole===x*L+y+1;t*=incident?A*B:(eq?A*A:B*B)}w[s]=t;a[s]=v;}
if(x===0){dp=w;gd=w.map((v,s)=>v*BigInt(a[s]));continue;}
let next=Array(M).fill(0n),ng=Array(M).fill(0n);
for(let s=0;s<M;s++){let sum=0n,gs=0n;for(let u=0;u<M;u++){let k=1n;for(let y=0;y<L;y++){let eq=(((s^u)>>y)&1)===0,inc=hole===x*L+y||hole===(x-1)*L+y;k*=inc?A*B:(eq?A*A:B*B)}sum+=k*dp[u];if(aligned)gs+=k*(gd[u]+BigInt(L-pop[s^u])*dp[u]);}
next[s]=sum*w[s];if(aligned)ng[s]=(gs+sum*BigInt(a[s]))*w[s];}
dp=next;gd=ng;}return [dp.reduce((a,b)=>a+b,0n),gd.reduce((a,b)=>a+b,0n)]}
let [z,g]=calc(-1,true), xx=0n;const seen=new Set(),holes=[];for(let x=0;x<L;x++)for(let y=0;y<L;y++){let id=x*L+y;if(seen.has(id))continue;let orbit=new Set();for(let sx of [x,L-1-x])for(let sy of [y,L-1-y]){orbit.add(sx*L+sy);orbit.add(sy*L+sx)}for(let o of orbit)seen.add(o);let [zj]=calc(id,false);xx+=BigInt(orbit.size)*zj;holes.push({id,m:orbit.size,z:zj.toString()})}
const H=84n*z-2n*g-4n*xx;const S=10n**12n;const tileU=9n*H*S/z;
if(tileU!==-1812433242689721n)throw Error("tile mismatch");if((-196n*z-H)*1000n<=109n*49n*z)throw Error("tiling deficit");
// Alternate contraction literal, all holes, G_vertical, independently formed powers and alignment counts.
function alt(){const K=1<<L,pc=i=>{let r=0;while(i){i&=i-1;r++}return r},sqs=Array.from({length:L+1},(_,n)=>A**BigInt(2*n)),sqt=Array.from({length:L+1},(_,n)=>B**BigInt(2*n));
function val(c,j,a){return sqs[a]*sqt[c-j-a]*(A*B)**BigInt(j)}
function contract(holeX=-1,holeY=-1){let p=null,gs=null;for(let x=0;x<L;x++){let q=Array(K).fill(0n),gg=Array(K).fill(0n);for(let s=0;s<K;s++){let v=L-1-pc((s^(s>>1))&((1<<(L-1))-1));let j=0,m=0;if(x===holeX){if(holeY>0){j++;m+=+((((s>>(holeY-1))^(s>>holeY))&1)===0)}if(holeY<L-1){j++;m+=+((((s>>holeY)^(s>>(holeY+1)))&1)===0)}}
let w=val(L-1,j,v-m);if(p===null){q[s]=w;gg[s]=BigInt(v)*w;continue;}let sum=0n,sg=0n;for(let t=0;t<K;t++){let adj=L-pc(s^t),inc=+(x===holeX||x-1===holeX);let a=inc?+((((s^t)>>holeY)&1)===0):0;let span=val(L,inc,adj-a);sum+=p[t]*span;sg+=gs[t]*span;}q[s]=sum*w;gg[s]=(sg+BigInt(v)*sum)*w;}p=q;gs=gg;}return [p.reduce((x,y)=>x+y,0n),gs.reduce((x,y)=>x+y,0n)]}
let [zz,gg]=contract();let xxx=0n;for(let i=0;i<L;i++)for(let j=0;j<L;j++)xxx+=contract(i,j)[0];if(z!==zz||g!==2n*gg||xx!==xxx)throw Error("alternate mismatch");}
alt();
// Rank exact proof replay:
const cases=[
{L:21,h:4,U:tileU,name:"O441h4 tile"},
{L:12,h:4,U:-593301773275613n,name:"O144h4"},
{L:11,h:4,U:-498571204194602n,name:"O121h4"},
{L:11,h:3.5,U:-440510254256853n,name:"O121h3.5"},
{L:8,h:3,U:-202492375512896n,name:"O64h3"},
{L:12,h:2.5,U:-391188279325350n,name:"O144h2.5"}];
function maxEdges(r){let k=0;while(k*k<4*r)k++;return 2*r-k}
function beta(B,r){let m=maxEdges(r);if(r===2)return 2n*B+4n;return [B*BigInt(maxEdges(r+2)),B*BigInt(m+1)+4n*BigInt(4*r-2*m)].reduce((a,b)=>a<b?a:b)}
function pass(x,k,h2,B){let d0=1n,d1=x;if(d1<=0n)return false;for(let r=2;r<=k;r+=2){let d2=(x+BigInt((h2-4)*r)*S)*d1-beta(B,r-2)*S*S*d0;if(d2<=0n)return false;d0=d1;d1=d2}return true}
function ceil12(n,d){return (n*S+d-1n)/d}
let output=[];for(let c of cases){let N=c.L*c.L,B=BigInt(2*c.L*(c.L-1)),delta=-BigInt(c.h*2)*BigInt(N)*S/2n-c.U,rows=[];for(let k=0;k+2<=N;k+=2){let x=0n;if(k){if(delta<=0n||!pass(delta-1n,k,2*c.h,B))break;let lo=0n,hi=delta-1n;while(lo+1n<hi){let mid=(lo+hi)/2n;if(pass(mid,k,2*c.h,B))hi=mid;else lo=mid;}x=hi;if(pass(x-1n,k,2*c.h,B)||!pass(x,k,2*c.h,B))throw Error("binary bound");}
let g=delta-x;if(g<=0n)break;let b2=beta(B,k)*S*S;rows.push({k,x:x.toString(),g:g.toString(),B2:beta(B,k).toString(),n:b2,d:b2+g*g});}
let pn=1n,pd=1n;for(let i=rows.length-1;i>=0;i--){let r=rows[i];pn*=r.n;pd*=r.d;r.p1scaled=ceil12(r.n,r.d).toString();r.pnestscaled=ceil12(pn,pd).toString();delete r.n;delete r.d}
output.push({name:c.name,N,B:B.toString(),delta:delta.toString(),rows})}
console.log(JSON.stringify(output,null,2));