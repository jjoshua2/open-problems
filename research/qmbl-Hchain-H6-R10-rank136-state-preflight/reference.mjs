/* SPDX-License-Identifier: Apache-2.0
Hosted preflight arithmetic for H6 state: independent literal permutation
versus factored determinants. This is not JAX, verifier or Monte Carlo.
*/
const bank=()=>{let a=[{s:[0,0,0,0,0,0],n:1,d:1}];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){let d=10*(j-i);for(let k=0;k<3;k++)for(let [x,y,n,e]of [[1+k,1+k,-41*[1,1,-2][k],100*d**3],[1+k,4+k,8*[1,1,-1][k],5*d**4],[4+k,1+k,-8*[1,1,-1][k],5*d**4]]){let s=Array(6).fill(0);s[i]=x;s[j]=y;a.push({s,n,d:e})}}return a};
const b=bank(),up=[0,2,4],dn=[1,3,5],perms=[[0,1,2],[1,2,0],[2,0,1],[2,1,0],[0,2,1],[1,0,2]];
function orb(p,i,s,row=0){let [x,y,z]=[p[0],p[1],p[2]-10*i],r=Math.hypot(x,y,z);return [1,x*(1+r/4),y*(1+r/4),z*(1+r/4),x*z,y*z,z*z-(x*x+y*y)/2][s]*Math.exp(row-r)}
function literal(p){let z=0;for(let {s,n,d} of b)for(let [i,u]of perms.entries())for(let [j,v]of perms.entries()){let a=n/d*(i<3?1:-1)*(j<3?1:-1);for(let k=0;k<3;k++)a*=orb(p[k],up[u[k]],s[up[u[k]]])*orb(p[k+3],dn[v[k]],s[dn[v[k]]]);z+=a}return z}
function factored(p){let row=p.map(p=>Math.hypot(1,p[0],p[1],p[2]-25));const det=a=>{let u=a[0],v=a[1].map((x,i)=>x-u[i]),w=a[2].map((x,i)=>x-u[i]);return u[0]*(v[1]*w[2]-v[2]*w[1])-u[1]*(v[0]*w[2]-v[2]*w[0])+u[2]*(v[0]*w[1]-v[1]*w[0])};let z=0;for(let {s,n,d}of b){let a=(sites,k)=>p.slice(k,k+3).map((x,j)=>sites.map(i=>orb(x,i,s[i],row[k+j])));z+=n/d*det(a(up,0))*det(a(dn,3))}return {logabs:Math.log(Math.abs(z))-row.reduce((a,b)=>a+b,0),sign:Math.sign(z)}}
let configs=[];for(let t=0;t<12;t++){let p=[...up,...dn].map((i,j)=>[.13*Math.sin(1+t+j),.29*Math.cos(3*t+j),i*10+.11*Math.sin(j+2*t)+.3]);configs.push(p);let pp=p.map(x=>x.slice());[pp[t%3],pp[(t+1)%3]]=[pp[(t+1)%3],pp[t%3]];configs.push(pp);let qq=p.map(x=>x.slice());qq[0][2]+=t%3===0?9.8:0;configs.push(qq)}
let result=configs.map(p=>{let a=literal(p),b=factored(p);if(!Number.isFinite(b.logabs)||Math.sign(a)!==b.sign||Math.abs(Math.log(Math.abs(a))-b.logabs)>1e-10)throw Error("amplitude mismatch");return {x:p.flat(),logpsi:[Math.log(Math.abs(a)),a<0?Math.PI:0],factored_logabs:b.logabs,error:Math.abs(Math.log(Math.abs(a))-b.logabs)}});
for(let i=0;i<result.length;i+=3){if(Math.abs(result[i].logpsi[0]-result[i+1].logpsi[0])>1e-10||result[i].logpsi[1]===result[i+1].logpsi[1])throw Error("antisymmetry")}
const nodes=configs[0].map(x=>x.slice());nodes[1]=nodes[0].slice();if(factored(nodes).sign!==0)throw Error("same-spin node");
if(b.length!==136)throw Error("rank");
function lapOrb(p,i,s){let [x,y,z]=[p[0],p[1],p[2]-10*i],r=Math.hypot(x,y,z),v=[1,x,y,z,x*z,y*z,z*z-(x*x+y*y)/2][s];return v*Math.exp(-r)*(s===0?1-2/r:s<=3?-.5+r/4-3/r:1-6/r)}
function literalLocal(p){let z=0,lap=0;for(let {s,n,d}of b)for(let [i,u]of perms.entries())for(let [j,v]of perms.entries()){let c=n/d*(i<3?1:-1)*(j<3?1:-1),sites=[...u.map(k=>up[k]),...v.map(k=>dn[k])],a=sites.map((k,j)=>orb(p[j],k,s[k])),l=sites.map((k,j)=>lapOrb(p[j],k,s[k]));z+=c*a.reduce((a,b)=>a*b,1);for(let k=0;k<6;k++)lap+=c*l[k]*a.reduce((a,b,j)=>j===k?a:a*b,1)}let V=0;for(let i=0;i<6;i++){for(let j=0;j<6;j++)V-=1/Math.hypot(p[i][0],p[i][1],p[i][2]-10*j);for(let j=i+1;j<6;j++){V+=1/Math.hypot(...p[i].map((x,k)=>x-p[j][k]));V+=1/(10*(j-i))}}return {T:-.5*lap/z,V,E_total:V-.5*lap/z}}
for(let i=0;i<configs.length;i++){let l=literalLocal(configs[i]);Object.assign(result[i],l)}
let fdmax=0;for(let i=0;i<6;i++){let p=configs[i],a=literal(p),h=0.0002,l=0;for(let k=0;k<18;k++){let vals=[-2,-1,1,2].map(j=>{let x=p.map(q=>q.slice());x[Math.floor(k/3)][k%3]+=j*h;return literal(x)/a});l+=(-vals[0]+16*vals[1]-30+16*vals[2]-vals[3])/(12*h*h)}fdmax=Math.max(fdmax,Math.abs(-l/2-result[i].T))}if(fdmax>1e-5)throw Error("analytic laplacian mismatch "+fdmax);
const receipt={fdmax,n:result.length,rank:b.length,maxLogError:Math.max(...result.map(x=>x.error)),antisymmetryPairs:12,exactFactoredSameSpinNode:true,configs:result};
console.log(JSON.stringify(receipt,null,2));
