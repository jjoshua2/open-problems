'use strict';const fs=require('fs'),crypto=require('crypto');function read(p,h){let b=fs.readFileSync(p);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==h)throw Error('SHA '+p);return JSON.parse(b)}
function checkFloors(r){let f=new Map(r.evs.map(x=>[x.a,x]));for(let x of r.evs){let sum=0n;if(BigInt(x.sp[0])!==0n||x.ev.length!==r.K||x.sp.length!==r.K+1)throw Error('prefix dimensions');for(let i=0;i<x.ev.length;i++){if(i&&BigInt(x.ev[i])<BigInt(x.ev[i-1]))throw Error('sort');sum+=BigInt(x.ev[i]);if(sum!==BigInt(x.sp[i+1]))throw Error('prefix')}}function evalRank(u,v,a,b){let m=null;for(let i=0;i<=3;i++)for(let j=0;j<=3;j++){let z=BigInt(r.blocks[4*i+j])-BigInt(a)*BigInt(i)-BigInt(b)*BigInt(j);if(m===null||z<m)m=z}return BigInt(f.get(a).sp[u])+BigInt(f.get(b).sp[v])+m}for(let x of r.rows){if(evalRank(x.u,x.v,x.up,x.dn)!==BigInt(x.L)||evalRank(x.u,x.v,x.commonA,x.commonA)!==BigInt(x.common))throw Error('rank anchor')}return r.rows.length}
function thermalTB(r,summary,Tlist,windows){
let S=10n**60n,K=r.K,N0=summary.N,U=BigInt(summary.U),ceil=(a,b)=>(a+b-1n)/b,choose=(n,k)=>{if(k<0||k>n)return 0n;let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x},fMap=new Map(r.evs.map(x=>[x.a,x]));let C=Array.from({length:K+1},(_,i)=>choose(K,i));
function expUpper(g,t){if(g<0n)throw Error('negative');if(g===0n)return S;if(g>=200n*t)return 1n;let x=g*S/t,h=0;while(x>S){x/=2n;h++}let term=S,sum=S;for(let i=1n;i<=24n;i++){term=term*x/(S*i);sum+=term}let e=ceil(S*S,sum);for(let i=0;i<h;i++)e=ceil(e*e,S);return e>S?S:e}
let out=[];
for(let t of Tlist.map(BigInt)){let expCache=new Map,rankCache=new Map;function ex(g){let key=String(g);if(!expCache.has(key))expCache.set(key,expUpper(g,t));return expCache.get(key)}
function rank(f,k){
 let key=f.a+':'+k;if(rankCache.has(key))return rankCache.get(key);let ev=f.ev.map(BigInt),fermi=ev[k===0?0:k-1],h=ev.slice(0,k).map(x=>fermi-x),p=ev.slice(k).map(x=>x-fermi);if(h.some(x=>x<0n)||p.some(x=>x<0n))throw Error('rank order');
 let dp=values=>{let a=[S];for(let x of values){let w=ex(x);a.push(0n);for(let j=a.length-1;j>0;j--)a[j]+=ceil(a[j-1]*w,S)}return a};let A=dp(h),B=dp(p),z=0n;for(let i=0;i<Math.min(A.length,B.length);i++)z+=ceil(A[i]*B[i],S);rankCache.set(key,z);return z
}
for(let ensemble of ["canonical","grand"]){
let bad=r.rows.filter(x=>ensemble==="canonical"?x.u+x.v===N0&&(x.v-x.u)/2>summary.fixedMaxM:(x.u+x.v<summary.globalN[0]||x.u+x.v>summary.globalN[1]||(x.v-x.u)/2>summary.globalMaxM));let total=ensemble==="canonical"?choose(2*K,N0):2n**BigInt(2*K),badDim=bad.reduce((s,x)=>s+BigInt(x.u===x.v?1:2)*C[x.u]*C[x.v],0n);
for(let win of ensemble==="canonical"?[["0","0"]]:windows){
let lo=BigInt(win[0]),hi=BigInt(win[1]),data={};for(let mode of ["ind","common"]){
 let min=null,Bdim=0n,Btrace=0n,strict=0,skip=0,stable=true;for(let x of bad){let d=x.u+x.v-N0,shift=BigInt(d)*(d>=0?hi:lo),g=BigInt(mode==="ind"?x.L:x.common)-U-shift;if(min===null||g<min)min=g;if(g<=0n){stable=false;continue}
 let e=ex(g),dim=C[x.u]*C[x.v],w=BigInt(x.u===x.v?1:2),bd=dim*e,bt=bd;
 // Rank floors are exactly prefix_u+prefix_v+local shift minimum. Free trace upper valid by minimax.
 let a=fMap.get(mode==="ind"?x.up:x.commonA),b=fMap.get(mode==="ind"?x.dn:x.commonA);if(g>=200n*t){skip++}else{let z=ceil(e*rank(a,x.u)*rank(b,x.v),S*S);if(z<bt){bt=z;strict++}}
 Bdim+=w*bd;Btrace+=w*bt
 }
 if(!stable){data[mode]={stable:false,minGap:String(min)};continue}
 let naive=(total-1n)*ex(min),p=b=>String(S*10n**12n/(S+b));data[mode]={stable:true,minGap:String(min),strict,skip,B:{naive:String(naive),rank:String(Bdim),trace:String(Btrace)},P:{naive:p(naive),rank:p(Bdim),trace:p(Btrace)}}
}
out.push({T:String(t),ensemble,mu:win,badUnordered:bad.length,badOrdered:bad.reduce((s,x)=>s+(x.u===x.v?1:2),0),totalDim:String(total),badDim:String(badDim),...data})
}
}
}
return{S:String(S),rows:out}
}
let a=read('rank-rows.json','f142ff4229c3f80406565b0ff5c7b514e31c93ae'),Ts=["1000000000","2000000000","5000000000","10000000000","15000000000","20000000000","25000000000","30000000000","40000000000","50000000000","75000000000","100000000000"],win=[["0","0"],["-20000000000","20000000000"]],checked=a.cases.map(checkFloors),results=a.cases.map((r,i)=>thermalTB(r,a.summary[i],Ts,win));console.log(JSON.stringify({checked,results},null,2));