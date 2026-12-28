function audit(base,q,authorWeights){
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
if(old.length!==818||u.length!==200||JSON.stringify(weights)!==JSON.stringify(authorWeights))throw Error('weights/scope');
let splitcache=new Map;function splits(mon,deg){let key=mon*8+deg;if(splitcache.has(key))return splitcache.get(key);let idx=dec(mon),out=[];for(let mask=0;mask<1<<idx.length;mask++){let a=[],b=[];for(let i=0;i<idx.length;i++)((mask>>i)&1?a:b).push(idx[i]);if(a.length<=deg)out.push([enc(a),b])}splitcache.set(key,out);return out}
function jet(a,f,deg){let m=new Map;for(let [mon,c]of a.m)for(let [key,inds]of splits(mon,deg)){let v=c;for(let i of inds){v*=f[i];if(!v)break}add(m,key,v)}return m}
function group(A,B,same,deg){let m=new Map,pairs=0;for(let x=0;x<A.length;x++)for(let y=0;y<(same?x+1:B.length);y++){let a=A[x],b=B[y],dif=a.p.map((p,k)=>b.p[k]-p),d=dif.reduce((v,p)=>v+p*p,0),f=dif.map(x=>G*BigInt(x)),J=jet(a,f,deg),P=jet(b,f.map(x=>-x),deg),v=0n;for(let [k,c]of J)if(P.has(k)){let a=dec(k),w=K2**BigInt(a.length);if(a.length===2&&a[0]===a[1])w*=2n;v+=c*P.get(k)*w}if(same&&x!==y)v*=2n;add(m,d,v);pairs++}return{pairs,groups:[...m].sort((a,b)=>a[0]-b[0]).map(([d,c])=>[d,String(c)])}}
let result=[];for(let [arm,x]of [['ordinary',u],['weighted',v]]){let Hx=apply(x),s=group(old,x,false,1),h=group(old,Hx,false,2),ss=group(x,x,true,1),hh=group(x,Hx,false,1);result.push({arm,s,h,ss,hh,Hx:Hx.length,terms:x.reduce((s,a)=>s+a.m.size,0)})}
return{census:S.map(a=>[a.length,a.reduce((s,b)=>s+b.m.size,0)]),old:old.length,oldNonzero:old.filter(a=>a.m.size).length,oldTerms:old.reduce((s,a)=>s+a.m.size,0),fullResidual:fullMap.size,weights,result,D:String(D),K:String(K),G:String(G)}
}return audit;