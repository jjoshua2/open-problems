'use strict';
// Unrelated exact integer toy: signed AP translation frame, all 16 Fock masks.
const n=4,d=1<<n;
function act(m,i,add){if(Boolean(m&(1<<i))===add)return null;let s=(m&((1<<i)-1)).toString(2).replaceAll("0","").length%2?-1:1;return [m^(1<<i),s]}
function zero(){return Array.from({length:d},()=>Array(d).fill(0))}
function hop(i,j){let A=zero();for(let m=0;m<d;m++)for(let [from,to] of [[i,j],[j,i]]){let t=act(m,from,false);if(t){let u=act(t[0],to,true);if(u)A[u[0]][m]+=t[1]*u[1]}}return A}
function T(m,twist){let ids=[],s=1;for(let i=0;i<n;i++)if(m&(1<<i)){if(i===3&&twist)s=-s;ids.push((i+1)%n)}for(let i=0;i<ids.length;i++)for(let j=i+1;j<ids.length;j++)if(ids[i]>ids[j])s=-s;return [ids.reduce((x,i)=>x|(1<<i),0),s]}
function conjugate(A,twist){let B=zero();for(let i=0;i<d;i++)for(let j=0;j<d;j++){let [u,s]=T(i,twist),[v,t]=T(j,twist);B[u][v]=s*t*A[i][j]}return B}
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b), weights=[1,2,3,4], direct=zero();
function compress(twist,w){let B=zero(),a=hop(0,1);for(let i=0;i<4;i++){for(let r=0;r<d;r++)for(let c=0;c<d;c++)B[r][c]+=w[i]*a[r][c];a=conjugate(a,twist)}return B}
for(let i=0;i<4;i++){let a=hop(i,(i+1)%4),wi=weights[i]*(i===3?-1:1);for(let r=0;r<d;r++)for(let c=0;c<d;c++)direct[r][c]+=wi*a[r][c]}
let result={full256:eq(direct,compress(true,weights)),wrong_twist_rejected:!eq(direct,compress(false,weights)),equal_weight_mutant_rejected:!eq(direct,compress(true,[1,1,1,1]))};
if(!Object.values(result).every(Boolean))throw Error("generic control failure");
console.log(JSON.stringify(result));
