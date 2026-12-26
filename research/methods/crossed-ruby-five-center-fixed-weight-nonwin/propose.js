function motif(L=0){
const mod=(x)=>L?(x%L+L)%L:x,key=(e)=>[mod(e[0]),mod(e[1]),e[2]].join(),d=[[0,0],[1,0],[0,1]],decode=s=>s.split(',').map(Number),A=(x,y)=>d.map((_,k)=>key([x,y,k])),B=(x,y)=>d.map(([u,v],k)=>key([x+u,y+v,k])),end=s=>{let[x,y,k]=decode(s);return[A(x,y),B(x-d[k][0],y-d[k][1])]},spin=(a,b)=>[a,b].sort().join(':'),edge=(a,b)=>[a,b].sort().join(';');
function block(cs){let groups=[],all=[];for(let s of cs){let ends=end(s);if(cs.length===5){let z=cs.indexOf(s),ref=z<3?cs[(z+1)%3]:cs[z-3];if(!ends[0].includes(ref))ends.reverse();}let [a,b]=ends.map(t=>t.filter(x=>x!==s).map(t=>spin(s,t)));groups.push([[a[0],a[1]]],[[b[0],b[1]]]);groups.push(a.flatMap(x=>b.map(y=>[x,y])));all.push(...a,...b)}
let sites=[...new Set(all)],ix=new Map(sites.map((s,i)=>[s,i]));return{cs,sites,groups:groups.map(g=>g.map(e=>e.map(x=>ix.get(x)))),physical:groups.map(g=>g.map(e=>edge(...e))) }}
let a=A(0,0),arms=a.slice(0,2).map(s=>end(s)[1].filter(t=>s!==t));return {choices:arms[0].flatMap(x=>arms[1].map(y=>block([...a,x,y]))),block,A,B,end,key,spin,edge}}
function solve(multipliers=null){
let m=motif(),g=m.choices[0],n=g.sites.length,pc=x=>{let n=0;for(;x;x&=x-1)n++;return n},s=Array.from({length:1<<n},(_,i)=>i).filter(i=>pc(i)===7),N=s.length,ix=new Int32Array(1<<n).fill(-1);s.forEach((x,i)=>ix[x]=i);let b=g.groups.flatMap((a,j)=>a.map(([u,v])=>({u,v,j}))),nb=b.length,sw=new Int32Array(N*nb),sg=new Int8Array(N*nb);for(let i=0;i<N;i++)for(let k=0;k<nb;k++){let {u,v}=b[k],diff=((s[i]>>u)^(s[i]>>v))&1;sg[i*nb+k]=diff?-1:1;sw[i*nb+k]=diff?ix[s[i]^(1<<u)^(1<<v)]:-1}
const norm=x=>{let v=Math.sqrt(x.reduce((s,t)=>s+t*t,0));for(let i=0;i<x.length;i++)x[i]/=v;return x},dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
function solve(w,steps=180,seed=null){let x=seed?Float64Array.from(seed):norm(Float64Array.from(s,(a,i)=>Math.sin((i+1)*1.431)+Math.cos((a+1)*.71467))),y=new Float64Array(N),ww=b.map(a=>w[a.j]),diag=new Float64Array(N);for(let i=0;i<N;i++){let t=0;for(let k=0;k<nb;k++)t+=sg[i*nb+k]*ww[k]/4;diag[i]=t}let upper=ww.reduce((a,b)=>a+Math.abs(b),0)*.75+1;
for(let it=0;it<steps;it++){for(let i=0,error=0;i<N;i++){let h=(upper-diag[i])*x[i],o=i*nb;for(let k=0;k<nb;k++){let t=sw[o+k];if(t>=0)h-=ww[k]*x[t]/2}y[i]=h}norm(y);[x,y]=[y,x]}
let M=Array(15).fill(0);for(let i=0;i<N;i++)for(let k=0;k<nb;k++){let o=i*nb+k,t=sw[o],v=sg[o]*x[i]*x[i]/4+(t>=0?x[i]*x[t]/2:0);M[b[k].j]+=v}let E=dot(w,M);return {E,site:E/10,M,x}}
let W=Array(15).fill(1),roles=[[0,1,3,4,6,7,9,10,12,13],[2,5,8,11,14]],hist=[],x=null;
function project(w){for(let rr of roles){let target=rr.length,lo=-10,hi=10;for(let it=0;it<50;it++){let mid=(lo+hi)/2,u=rr.reduce((a,k)=>a+Math.max(.05,w[k]-mid),0);if(u>target)lo=mid;else hi=mid}for(let k of rr)w[k]=Math.max(.05,w[k]-(lo+hi)/2)}return w}
let best=null;for(let step=0;step<32;step++){let r=solve(W,step===0?450:200,x);x=r.x;hist.push({step,W:W.slice(),site:r.site});if(!best||r.site>best.site)best={site:r.site,W:W.slice(),x:Array.from(r.x)};let lr=.9/Math.sqrt(1+step/3);W=project(W.map((a,k)=>a+lr*r.M[k]))}
let ints=best.W.map(x=>Math.round(1000*x));for(let rr of roles){let z=rr.reduce((s,k)=>s+ints[k],0);ints[rr[0]]+=1000*rr.length-z}
let final=solve(ints.map(a=>a/1000),1000,best.x),q=Array.from(final.x,x=>Math.round(x*1e8));
return{hist,best:{site:best.site,W:best.W},final:{site:final.site,ints,q,s,groups:g.groups,seed:g.cs},uniform:hist[0]}}
