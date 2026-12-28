function independent(base,ref){
const L=30,K=8n*10n**11n,G=151986841536n,D=2n*K*K,K2=K*K,sh=D*4853n/1000n;
let enc=a=>a.reduce((k,i)=>k*32+i+1,0),dec=k=>{let a=[];while(k){a.unshift(k%32-1);k=Math.floor(k/32)}return a},sort=a=>a.sort((x,y)=>x-y),arrKey=(a)=>enc(sort(a)),add=(m,k,c)=>{if(c){let v=(m.get(k)||0n)+c;if(v)m.set(k,v);else m.delete(k)}},rot=(p,d)=>Array.from({length:L},(_,i)=>p[(i+d+L)%L]),ridx=(i,d)=>(i-d+L)%L;
let baseS=base.p.map((p,i)=>({p:p.map(x=>x*2),m:new Map([[0,BigInt(base.q[i])]])}));if(baseS.length!==117||baseS.some(x=>x.p.reduce((a,b)=>a+b,0)!==16||!x.m.get(0)))throw Error("base");
function apply(A){let M=new Map;function E(p,mon,c){let key=p.join();if(!M.has(key))M.set(key,{p,m:new Map});add(M.get(key).m,mon,c)}
for(let a of A){let h=a.p.map((x,i)=>BigInt(x-(i===0?16:0))),z=h.map(x=>G*x),Ep=G*G*BigInt(a.p.reduce((s,v)=>s+v*v,0)-32*a.p[0])+sh,sp=z.flatMap((v,i)=>v?[[i,v]]:[]),rp=[rot(a.p,-1),rot(a.p,1)];
for(let [mon,c]of a.m){let idx=dec(mon);E(a.p,mon,(Ep+K2*BigInt(idx.length))*c);
for(let [i,v]of sp)E(a.p,arrKey(idx.concat([i])),v*c);for(let j=0;j<idx.length;j++)if(z[idx[j]])E(a.p,enc(idx.filter((_,i)=>i!==j)),K2*z[idx[j]]*c);
for(let [j,d]of [-1,1].entries())E(rp[j],arrKey(idx.map(i=>ridx(i,d))),-D*c)
}}
return [...M.values()].filter(x=>x.m.size)}
let S=[baseS];for(let i=0;i<3;i++)S.push(apply(S[i]));let census=S.map(x=>({support:x.length,terms:x.reduce((n,a)=>n+a.m.size,0),max:Math.max(...x.map(a=>a.m.size))}));
let splitcache=new Map,fac=[1n,1n,2n,6n];function splits(mon,deg){let key=mon*4+deg;if(splitcache.has(key))return splitcache.get(key);let idx=dec(mon),out=[];for(let mask=0;mask<1<<idx.length;mask++){let a=[],b=[];for(let i=0;i<idx.length;i++)((mask>>i)&1?a:b).push(idx[i]);if(a.length<=deg)out.push([enc(a),b])}splitcache.set(key,out);return out}
function jet(a,f,deg){let m=new Map;for(let [mon,c]of a.m)for(let [key,inds]of splits(mon,deg)){let v=c;for(let i of inds){v*=f[i];if(!v)break}add(m,key,v)}return m}
let wcache=new Map([[0,1n]]);function weight(key){if(wcache.has(key))return wcache.get(key);let idx=dec(key),v=K2**BigInt(idx.length);for(let i=0;i<idx.length;){let j=i+1;while(j<idx.length&&idx[i]===idx[j])j++;v*=fac[j-i];i=j}wcache.set(key,v);return v}
function group(i,j){let m=new Map,A=S[i],B=S[j],deg=Math.min(i,j),pairs=0;for(let x=0;x<A.length;x++)for(let y=0;y<(i===j?x+1:B.length);y++){let a=A[x],b=B[y],dif=a.p.map((p,k)=>b.p[k]-p),d=dif.reduce((v,p)=>v+p*p,0),f=dif.map(x=>G*BigInt(x)),J=jet(a,f,deg),P=jet(b,f.map(x=>-x),deg),v=0n;for(let [key,c]of J)if(P.has(key))v+=c*P.get(key)*weight(key);if(i===j&&x!==y)v*=2n;m.set(d,(m.get(d)||0n)+v);pairs++}let packed=[...m].sort((a,b)=>a[0]-b[0]).map(([d,c])=>[d,String(c)]);return{ij:[i,j],pairs,groups:packed}}
let map=new Map;for(let [i,j]of [[0,0],[0,1],[1,1],[1,2],[2,2],[2,3],[0,2],[1,3]]){let v=group(i,j);map.set(i+','+j,v)}
let checks=0;for(let row of ref){let [i,j]=row.index;for(let [k,x]of [['sg',map.get(i+','+j)],['hg',map.get(i+','+(j+1))]]){if(!x||JSON.stringify(x.groups)!==JSON.stringify(row[k]))throw Error('group mismatch '+i+','+j+' '+k);checks+=x.groups.length}}
return{census,rows:[...map.values()],checks,D:String(D)}
}
const fs=require('fs');console.log(JSON.stringify(independent(JSON.parse(fs.readFileSync('base-q.json'))[1].refit[2],JSON.parse(fs.readFileSync('author-rows.json'))),null,2));