function continuation(st,prior){
const K=1600000000000n,G=114891252931n,D=2n*K*K,S=D*3147n/1000n,L=30;
const dec=k=>{let a=[];while(k){a.unshift(k%32-1);k=Math.floor(k/32)}return a};
const enc=a=>a.reduce((s,v)=>32*s+v+1,0);
const canon=a=>enc(a.sort((x,y)=>x-y));
function put(M,p,k,c){if(c===0n)return;let s=p.join(","),o=M.get(s);if(!o){o={p,m:new Map};M.set(s,o)}let z=(o.m.get(k)||0n)+c;if(z)o.m.set(k,z);else o.m.delete(k)}
function action(M){
let N=new Map;for(const {p,m} of M.values()){
let z=p.map((v,i)=>G*BigInt(v-(i===0?32:0))),constant=S-1024n*G*G+z.reduce((a,b)=>a+b*b,0n);
let pL=p.slice(1).concat(p[0]),pR=[p[29],...p.slice(0,29)];
for(const [k,c]of m){let a=dec(k);
put(N,p,k,c*(constant+K*K*BigInt(a.length)));
for(let i=0;i<L;i++)if(z[i])put(N,p,canon([...a,i]),c*z[i]);
let occ=Array(L).fill(0);for(let v of a)occ[v]++;
for(let i=0;i<L;i++)if(occ[i]&&z[i]){let b=a.slice();b.splice(b.indexOf(i),1);put(N,p,enc(b),c*K*K*z[i]*BigInt(occ[i]));}
put(N,pL,canon(a.map(i=>(i+29)%30)),-D*c);
put(N,pR,canon(a.map(i=>(i+1)%30)),-D*c);
}
}return N;
}
let P=new Map;
for(const [A,mult] of [[st.psi,BigInt(prior.q[0])*BigInt(prior.m)],[st.weighted,BigInt(prior.q[1])]])for(const {p,m}of A)for(const[k,c]of m)put(P,p,k,BigInt(c)*mult);
const R=action(P),RR=action(R),RRR=action(RR);
const pack=M=>[...M.values()].filter(x=>x.m.size>0).map(x=>({p:x.p,m:[...x.m].sort((a,b)=>a[0]-b[0]).map(([k,v])=>[k,String(v)])})).sort((a,b)=>a.p.join(",").localeCompare(b.p.join(",")));
const A=[P,R,RR,RRR].map(pack);return {psi:A[0],r:A[1],rr:A[2],rrr:A[3],counts:A.map(a=>[a.length,a.reduce((n,x)=>n+x.m.length,0)]),maxDegree:A.map(a=>Math.max(...a.flatMap(x=>x.m.map(([k])=>dec(k).length))))};
}