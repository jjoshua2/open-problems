function build(base,q,authorWeights){
const L=30,K=16n*10n**11n,G=114891252931n,D=2n*K*K,K2=K*K,sh=D*3147n/1000n;
let enc=a=>a.reduce((k,i)=>k*32+i+1,0),dec=k=>{let a=[];while(k){a.unshift(k%32-1);k=Math.floor(k/32)}return a},sort=a=>a.sort((x,y)=>x-y),arrKey=(a)=>enc(sort(a)),add=(m,k,c)=>{if(c){let v=(m.get(k)||0n)+c;if(v)m.set(k,v);else m.delete(k)}},rot=(p,d)=>Array.from({length:L},(_,i)=>p[(i+d+L)%L]),ridx=(i,d)=>(i-d+L)%L;
let baseS=base.p.map((p,i)=>({p:p.slice(),m:new Map([[0,BigInt(base.q[i])]])}));if(baseS.length!==200||baseS.some(x=>x.p.reduce((a,b)=>a+b,0)!==32))throw Error("base");
function apply(A){let M=new Map;function E(p,mon,c){let key=p.join();if(!M.has(key))M.set(key,{p,m:new Map});add(M.get(key).m,mon,c)}
for(let a of A){let h=a.p.map((x,i)=>BigInt(x-(i===0?32:0))),z=h.map(x=>G*x),Ep=G*G*BigInt(a.p.reduce((s,v)=>s+v*v,0 )-64*a.p[0])+sh,sp=z.flatMap((v,i)=>v?[[i,v]]:[]),rp=[rot(a.p,-1),rot(a.p,1)];
for(let [mon,c]of a.m){let idx=dec(mon);E(a.p,mon,(Ep+K2*BigInt(idx.length))*c);
for(let [i,v]of sp)E(a.p,arrKey(idx.concat([i])),v*c);for(let j=0;j<idx.length;j++)if(z[idx[j]])E(a.p,enc(idx.filter((_,i)=>i!==j)),K2*z[idx[j]]*c);
for(let [j,d]of [-1,1].entries())E(rp[j],arrKey(idx.map(i=>ridx(i,d))),-D*c)
}}
return [...M.values()].filter(x=>x.m.size)}

let S=[baseS];for(let i=0;i<3;i++)S.push(apply(S[i]));let oldMap=new Map;for(let k=0;k<4;k++)for(let a of S[k]){let key=a.p.join();if(!oldMap.has(key))oldMap.set(key,{p:a.p,m:new Map});let b=oldMap.get(key);for(let [m,c]of a.m)add(b.m,m,c*BigInt(q[k])*D**BigInt(3-k))}let old=[...oldMap.values()],full=apply(old),mu=-4570636041n*D/1000000000000n,fullMap=new Map(full.map(a=>[a.p.join(),a]));for(let a of old){let k=a.p.join();if(!fullMap.has(k))fullMap.set(k,{p:a.p,m:new Map});let b=fullMap.get(k);for(let [m,c]of a.m)add(b.m,m,-mu*c)}
let weights=[],u=[],v=[];for(let p of base.p){let h=p.map((x,i)=>BigInt(x-(i===0?32:0))),den=2n*K*K+G*G*h.reduce((s,x)=>s+x*x,0n),w=(2000000n*K*K+den/2n)/den,a=fullMap.get(p.join()),m=new Map([...a?.m??[]].filter(([k,c])=>dec(k).length<=1)),n=new Map([...m].map(([k,c])=>[k,c*w]));weights.push(String(w));u.push({p,m});v.push({p,m:n})}

if(JSON.stringify(weights)!==JSON.stringify(authorWeights))throw Error("weights");
let curr=new Map;function append(A,f){for(let a of A){let k=a.p.join();if(!curr.has(k))curr.set(k,{p:a.p,m:new Map});let b=curr.get(k);for(let [j,c]of a.m)add(b.m,j,f*c);}}
append(old,1000000000000n*D*1000000n);append(v,-41788726655n);let psi=[...curr.values()].filter(a=>a.m.size);
let RR=new Map(apply(psi).map(a=>[a.p.join(),a])),mu2=-4576101252n*D/1000000000000n;for(let a of psi){let k=a.p.join();if(!RR.has(k))RR.set(k,{p:a.p,m:new Map});for(let[j,c]of a.m)add(RR.get(k).m,j,-mu2*c)}
let dis=i=>Math.min(i,30-i),ordinary=[],weighted=[],wmin=null,wmax=0n;for(let p of base.p){let a=RR.get(p.join()),m=new Map,n=new Map,h=p.map((x,i)=>BigInt(x-(i===0?32:0))),z=G*G*h.reduce((s,x)=>s+x*x,0n);for(let[j,c]of a?.m??[]){let idx=dec(j);if(idx.length!==2||idx.some(i=>dis(i)>2))continue;let den=4n*K2+z+K2*BigInt(idx.reduce((s,i)=>s+dis(i),0)),w=(4000000n*K2+den/2n)/den;if(w<=0n)throw Error("weight");wmin=wmin===null||w<wmin?w:wmin;wmax=w>wmax?w:wmax;m.set(j,c);n.set(j,c*w)}
if(m.size){ordinary.push({p,m});weighted.push({p,m:n})}}
let pack=A=>A.map(a=>({p:a.p,m:[...a.m].map(([j,v])=>[j,String(v)])})),counts=A=>[A.length,A.reduce((s,a)=>s+a.m.size,0)];return {psi:pack(psi),ordinary:pack(ordinary),weighted:pack(weighted),Hord:pack(apply(ordinary)),Hweight:pack(apply(weighted)),counts:{psi:counts(psi),ordinary:counts(ordinary),weighted:counts(weighted),Hord:counts(apply(ordinary)),Hweight:counts(apply(weighted)),wmin:String(wmin),wmax:String(wmax)}}}
