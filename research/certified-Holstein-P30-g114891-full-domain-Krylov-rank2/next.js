
function next(st,exact){
const L=30,K=16n*10n**11n,G=114891252931n,D=2n*K*K,K2=K*K,sh=D*3147n/1000n;
let enc=a=>a.reduce((k,i)=>k*32+i+1,0),dec=k=>{let a=[];while(k){a.unshift(k%32-1);k=Math.floor(k/32)}return a},sort=a=>a.sort((x,y)=>x-y),arrKey=(a)=>enc(sort(a)),add=(m,k,c)=>{if(c){let v=(m.get(k)||0n)+c;if(v)m.set(k,v);else m.delete(k)}},rot=(p,d)=>Array.from({length:L},(_,i)=>p[(i+d+L)%L]),ridx=(i,d)=>(i-d+L)%L;
function apply(A){let M=new Map;function E(p,mon,c){let key=p.join();if(!M.has(key))M.set(key,{p,m:new Map});add(M.get(key).m,mon,c)}
for(let a of A){let h=a.p.map((x,i)=>BigInt(x-(i===0?32:0))),z=h.map(x=>G*x),Ep=G*G*BigInt(a.p.reduce((s,v)=>s+v*v,0 )-64*a.p[0])+sh,sp=z.flatMap((v,i)=>v?[[i,v]]:[]),rp=[rot(a.p,-1),rot(a.p,1)];
for(let [mon,c]of a.m){let idx=dec(mon);E(a.p,mon,(Ep+K2*BigInt(idx.length))*c);
for(let [i,v]of sp)E(a.p,arrKey(idx.concat([i])),v*c);for(let j=0;j<idx.length;j++)if(z[idx[j]])E(a.p,enc(idx.filter((_,i)=>i!==j)),K2*z[idx[j]]*c);
for(let [j,d]of [-1,1].entries())E(rp[j],arrKey(idx.map(i=>ridx(i,d))),-D*c)
}}
return [...M.values()].filter(x=>x.m.size)}


const M=new Map,merge=(A,m)=>{for(let a of A){let k=a.p.join();if(!M.has(k))M.set(k,{p:a.p,m:new Map});for(let [i,c]of a.m)add(M.get(k).m,i,BigInt(c)*m)}};
merge(st.psi,BigInt(exact.q[0])*BigInt(exact.m));merge(st.weighted,BigInt(exact.q[1]));
let psi=[...M.values()].filter(a=>a.m.size),r=apply(psi),rr=apply(r);
let pack=A=>A.map(a=>({p:a.p,m:[...a.m].map(([j,v])=>[j,String(v)])})),counts=A=>[A.length,A.reduce((s,a)=>s+a.m.size,0)];return {psi:pack(psi),r:pack(r),rr:pack(rr),counts:[counts(psi),counts(r),counts(rr)]};
}