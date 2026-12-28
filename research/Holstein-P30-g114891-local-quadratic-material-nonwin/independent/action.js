function alternate(base,q,weights){
const K=1600000000000n,G=114891252931n,D=2n*K*K,S=D*3147n/1000n, L=30;
const key=x=>x.join(","),decode=k=>k===""?[]:k.split(",").map(Number), norm=x=>key(x.sort((a,b)=>a-b));
function add(A,p,m,c){if(!c)return;let k=key(p),r=A.get(k);if(!r){r={p,m:new Map};A.set(k,r)}let z=(r.m.get(m)||0n)+c;if(z)r.m.set(m,z);else r.m.delete(m)}
function apply(A){let B=new Map;for(let {p,m} of A.values()){let z=p.map((v,i)=>G*BigInt(v-32*(i===0))),v=S-G*G*1024n+z.reduce((a,b)=>a+b*b,0n);for(let [s,c]of m){let a=decode(s);add(B,p,s,c*(v+K*K*BigInt(a.length)));for(let i=0;i<L;i++)if(z[i])add(B,p,norm([...a,i]),z[i]*c);for(let i=0;i<a.length;){let j=i+1;while(j<a.length&&a[j]===a[i])j++;add(B,p,key(a.filter((_,k)=>k!==i)),BigInt(j-i)*K*K*z[a[i]]*c);i=j}for(let d of [1,-1]){let b=Array(L);for(let i=0;i<L;i++)b[(i+d+L)%L]=p[i];add(B,b,norm(a.map(i=>(i+d+L)%L)),-D*c)}}}return B}
let start=new Map,old=new Map;for(let [i,p] of base.p.entries())add(start,p,"",BigInt(base.q[i]));let next=start;
function accumulate(target,source,c){for(let {p,m} of source.values())for(let [s,v]of m)add(target,p,s,c*v)}
for(let i=0;i<4;i++){accumulate(old,next,BigInt(q[i])*D**BigInt(3-i));if(i<3)next=apply(next)}
let R=apply(old);accumulate(R,old,D*4570636041n/10n**12n);let prior=new Map;for(let [i,p]of base.p.entries()){let h=p.reduce((a,x,j)=>a+(BigInt(x-32*(j===0)))**2n,0n),d=D+G*G*h,w=(2n*1000000n*D+d)/(2n*d);if(w!==BigInt(weights[i]))throw Error("w");for(let [s,c]of R.get(key(p))?.m??[])if(decode(s).length<2)add(prior,p,s,c*w)}
let psi=new Map;accumulate(psi,old,10n**18n*D);accumulate(psi,prior,-41788726655n);R=apply(psi);accumulate(R,psi,D*4576101252n/10n**12n);
let ord=new Map,wei=new Map,wmin=1000000n,wmax=0n;const dist=i=>Math.min(i,L-i);for(let p of base.p){let h=p.reduce((a,x,j)=>a+BigInt(x-32*(j===0))**2n,0n);for(let [s,c]of R.get(key(p))?.m??[]){let a=decode(s);if(a.length!==2||a.some(i=>dist(i)>2))continue;let d=2n*D+G*G*h+K*K*BigInt(dist(a[0])+dist(a[1])),w=(4000000n*D+d)/(2n*d);wmin=w<wmin?w:wmin;wmax=w>wmax?w:wmax;add(ord,p,s,c);add(wei,p,s,c*w)}}
let pack=A=>[...A.values()].filter(a=>a.m.size).map(a=>({p:a.p,m:[...a.m].map(([s,c])=>[decode(s).reduce((a,i)=>a*32+i+1,0),String(c)])}));return {psi:pack(psi),ordinary:pack(ord),weighted:pack(wei),Hord:pack(apply(ord)),Hweight:pack(apply(wei)),wmin:String(wmin),wmax:String(wmax)}}
