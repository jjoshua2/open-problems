function group(A,B,same,deg,begin=0,end=A.length){
const K=16n*10n**11n,G=114891252931n,K2=K*K,enc=a=>a.reduce((k,i)=>k*32+i+1,0),dec=k=>{let a=[];while(k){a.unshift(k%32-1);k=Math.floor(k/32)}return a},add=(m,k,c)=>{if(c){let v=(m.get(k)||0n)+c;if(v)m.set(k,v);else m.delete(k)}},cache=new Map,weights=new Map;
A=A.map(a=>({p:a.p,m:a.m.map(([j,c])=>[j,BigInt(c)])}));B=B.map(a=>({p:a.p,m:a.m.map(([j,c])=>[j,BigInt(c)])}));
function splits(mon){if(cache.has(mon))return cache.get(mon);let idx=dec(mon),out=[];for(let mask=0;mask<1<<idx.length;mask++){let a=[],b=[];for(let i=0;i<idx.length;i++)((mask>>i)&1?a:b).push(idx[i]);if(a.length<=deg)out.push([enc(a),b]);}cache.set(mon,out);return out}
function jet(a,f){let m=new Map;for(let [mon,c]of a.m)for(let [key,inds]of splits(mon)){let v=c;for(let i of inds){v*=f[i];if(!v)break}add(m,key,v)}return m}
function wt(key){if(weights.has(key))return weights.get(key);let a=dec(key),w=K2**BigInt(a.length);for(let i=0;i<a.length;){let j=i+1;while(j<a.length&&a[j]===a[i])j++;for(let k=2;k<=j-i;k++)w*=BigInt(k);i=j}weights.set(key,w);return w}
let m=new Map,pairs=0;for(let x=begin;x<end;x++)for(let y=0;y<(same?x+1:B.length);y++){let a=A[x],b=B[y],dif=a.p.map((p,k)=>b.p[k]-p),d=dif.reduce((v,p)=>v+p*p,0),f=dif.map(x=>G*BigInt(x)),J=jet(a,f),P=jet(b,f.map(x=>-x)),v=0n;for(let [k,c]of J)if(P.has(k))v+=c*P.get(k)*wt(k);if(same&&x!==y)v*=2n;add(m,d,v);pairs++}
return {pairs,groups:[...m].sort((a,b)=>a[0]-b[0]).map(([d,c])=>[d,String(c)])};
}