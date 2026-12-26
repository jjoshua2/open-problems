function compress(w,k,Q){
 const n=w*k,pop=x=>{let c=0;while(x){x&=x-1;c++}return c},b=Array.from({length:1<<n},(_,i)=>i).filter(i=>pop(i)===n/2),ix=new Map(b.map((x,i)=>[x,i])),all=(1<<n)-1,perms=[];
 for(let tx=0;tx<w;tx++)for(let sx of [1,-1])for(let sy of [1,-1])perms.push(Array.from({length:n},(_,i)=>{let x=i%w,y=i/w|0;return ((sy===1?y:k-1-y)*w+(tx+sx*x+w)%w)}));
 let canon=x=>{let c=x;for(let p of perms){let s=0;for(let i=0;i<n;i++)if(x>>i&1)s|=1<<p[i];c=Math.min(c,s,s^all);}return c},tab=new Map();for(let x of b){let c=canon(x);if(!tab.has(c))tab.set(c,Q[ix.get(c)]);}
 return {w,k,dim:b.length,orbits:tab.size,weights:[...tab.entries()]}}
