// Unrelated generic formula control. No QMBL target or production kernel.
// Execute with Node: node q14-formula-generic-timing.js
"use strict";
const V=x=>({t:"v",x}), C=x=>({t:"c",x}), plus=(a,b)=>({t:"+",a,b}), mul=(a,b)=>({t:"*",a,b});
const x=()=>V(1),y=()=>V(2),sum=()=>plus(x(),y());
const pow=k=>k===1?sum():mul(sum(),pow(k-1));
const identity=k=>plus(pow(k),mul(C(-1n),plus(mul(pow(k-1),x()),mul(pow(k-1),y()))));
const size=f=>f.t==="v"||f.t==="c"?1:1+size(f.a)+size(f.b);
const expand=f=>{if(f.t==="v")return new Map([[String(f.x),1n]]);if(f.t==="c")return new Map([["",f.x]]);let a=expand(f.a),b=expand(f.b),out=new Map;const add=(k,v)=>{const q=(out.get(k)||0n)+v;if(q===0n)out.delete(k);else out.set(k,q)};if(f.t==="+"){for(const [k,v] of a)add(k,v);for(const [k,v] of b)add(k,v)}else for(const [i,v] of a)for(const [j,w] of b)add(i+j,v*w);return out};
const evalHit=(f,v,d)=>{if(f.t==="c")return v.map(a=>a*f.x);if(f.t==="v"){let w=new Array(d).fill(0n),l=BigInt(2/f.x);for(let k=0;k<d-1;k++)w[k+1]=l*(v[k]-BigInt(k)*w[k]);return w}if(f.t==="+"){let a=evalHit(f.a,v,d),b=evalHit(f.b,v,d);return a.map((q,i)=>q+b[i])}return evalHit(f.a,evalHit(f.b,v,d),d)};
for(let k of [2,3,4]) {
 const f=identity(k),s=size(f),d=4*s*s,v=[1n,...new Array(d-1).fill(0n)];
 let start=Date.now(),e=expand(f),ms0=Date.now()-start;
 start=Date.now();let h=evalHit(f,v,d),ms1=Date.now()-start;
 const result={k,s,d,expanded_zero:e.size===0,hit_zero:h.every(q=>q===0n),expanded_ms:ms0,hit_ms:ms1};
 if(!result.expanded_zero||!result.hit_zero)throw Error("identity mismatch");
 console.log(JSON.stringify(result));
}
