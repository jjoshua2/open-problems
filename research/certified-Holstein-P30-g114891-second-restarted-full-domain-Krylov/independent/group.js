function contraction(A,B,tri,begin=0,end=B.length){
const G=114891252931n,K2=1600000000000n**2n,L=30;
const dec=k=>{let a=[];while(k){a.unshift(k%32-1);k=Math.floor(k/32)}return a};
const wt=new Map,cache=new Map,GP=Array.from({length:7},(_,k)=>G**BigInt(k));
function choose(n,r){let c=1n;for(let j=1;j<=r;j++)c=c*BigInt(n-j+1)/BigInt(j);return c}
function expand(k){if(cache.has(k))return cache.get(k);
let a=dec(k),z=[];for(let i=0;i<a.length;){let j=i+1;while(j<a.length&&a[j]===a[i])j++;z.push([a[i],j-i]);i=j}
let out=[];
function rec(i,j,rest,mask,bin,fact,deg){if(i===z.length){
wt.set(j,K2**BigInt(deg)*fact);out.push([j,rest,mask,bin*GP[rest.length]]);return
}let [v,n]=z[i];for(let r=0;r<=n&&r+deg<=5;r++){let k=j,f=fact;for(let t=0;t<r;t++){k=k*32+v+1;f*=BigInt(t+1)}
let rr=n===r?rest:[...rest,...Array(n-r).fill(v)];rec(i+1,k,rr,mask|(r<n?1<<v:0),bin*choose(n,r),f,deg+r)
}}
rec(0,0,[],0,1n,1n,0);cache.set(k,out);return out;
}
function prep(A){return A.map(x=>{let entries=[];for(let [k,c]of x.m){let v=BigInt(c);for(const [j,r,m,b] of expand(k))entries.push([j,r,m,v*b]);}let supp=[...new Set(entries.flatMap(e=>e[1]))].sort((a,b)=>a-b);return {p:x.p,entries,cache:new Map,supp,jets:new Map}})}
const X=prep(A),Y=tri?X:prep(B);
function jet(a,d,mask,sgn){let sig=a.supp.map(i=>d[i]*sgn).join(',');if(a.jets.has(sig))return a.jets.get(sig);let m=new Map;let active=a.cache.get(mask);if(!active){active=a.entries.filter(e=>(mask&e[2])===e[2]);if(a.cache.size<128)a.cache.set(mask,active)}for(const [k,inds,required,c]of active){let p=1;for(const i of inds)p*=d[i];if(sgn<0&&inds.length%2)p=-p;let v=p===1?c:p===-1?-c:c*BigInt(p),z=(m.get(k)||0n)+v;if(z)m.set(k,z);else m.delete(k)}if(a.jets.size<32)a.jets.set(sig,m);return m;}
let m=new Map,pairs=0;
for(let j=begin;j<end;j++){let b=Y[j];for(let i=0;i<(tri?j+1:X.length);i++){let a=X[i],d=new Int8Array(L),mask=0,D=0;for(let k=0;k<L;k++){let x=b.p[k]-a.p[k];if(x<-32||x>32)throw Error("exact displacement range");d[k]=x;if(x)mask|=1<<k;D+=x*x}
let p=jet(a,d,mask,1),q=jet(b,d,mask,-1),v=0n;
if(p.size>q.size)[p,q]=[q,p];
for(let [k,c]of p){let e=q.get(k);if(e)v+=c*e*wt.get(k)}if(tri&&i!==j)v*=2n;
if(v)m.set(D,(m.get(D)||0n)+v);pairs++;
}}
return {pairs,groups:[...m].filter(([k,v])=>v).sort((a,b)=>a[0]-b[0]).map(([k,v])=>[k,String(v)]),expandedTerms:[X.reduce((n,x)=>n+x.entries.length,0),Y.reduce((n,x)=>n+x.entries.length,0)]}
}