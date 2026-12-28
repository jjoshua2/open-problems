function altGroups(A,B,tri,deg,begin=0,end=B.length){
const G=114891252931n,K2=1600000000000n**2n,L=30;
const dec=x=>{let z=[];while(x){z.unshift(x%32-1);x=Math.floor(x/32)}return z};
let cache=new Map,wt=new Map;
function binom(n,r){let c=1n;for(let k=0;k<r;k++)c=c*BigInt(n-k)/BigInt(k+1);return c}
function expand(k){if(cache.has(k))return cache.get(k);let a=dec(k),b=[];for(let i=0;i<a.length;){let j=i+1;while(j<a.length&&a[j]===a[i])j++;b.push([a[i],j-i]);i=j}let out=[];function walk(i,key,rest,c,d,f){if(i===b.length){out.push([key,rest,c]);wt.set(key,f*K2**BigInt(d));return}let [v,n]=b[i];for(let r=0;r<=n&&d+r<=deg;r++){let kk=key,ff=f;for(let j=0;j<r;j++){kk=32*kk+v+1;ff*=BigInt(j+1)}walk(i+1,kk,[...rest,...Array(n-r).fill(v)],c*binom(n,r),d+r,ff)}}walk(0,0,[],1n,0,1n);cache.set(k,out);return out}
function prep(A){return A.map(a=>({p:a.p,terms:a.m.flatMap(([k,c])=>expand(k).map(([j,r,b])=>[j,r,BigInt(c)*b]))}))}
A=prep(A);B=prep(B);
function jet(a,f){let m=new Map;for(let [j,r,c]of a.terms){let v=c;for(let i of r){if(!f[i]){v=0n;break}v*=f[i]}if(v)m.set(j,(m.get(j)||0n)+v)}return m}
let groups=new Map,pairs=0;for(let j=begin;j<end;j++)for(let i=0;i<(tri?j+1:A.length);i++){let a=A[i],b=B[j],d=0,f=[],g=[];for(let k=0;k<L;k++){let x=b.p[k]-a.p[k];d+=x*x;let v=G*BigInt(x);f.push(v);g.push(-v)}let X=jet(a,f),Y=jet(b,g),n=0n;for(let [k,y]of Y){let x=X.get(k);if(x&&y)n+=x*y*wt.get(k)}if(tri&&i!==j)n*=2n;groups.set(d,(groups.get(d)||0n)+n);pairs++}
return {pairs,groups:[...groups].filter(([d,c])=>c).sort((a,b)=>a[0]-b[0]).map(([d,c])=>[d,String(c)])}
}