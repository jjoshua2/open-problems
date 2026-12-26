function verifyCounter(data){
 let bits=Array.from({length:36},(_,i)=>1n<<BigInt(i)),adj=Array.from({length:36},(_,i)=>{let x=i%6,y=i/6|0;return[(x+1)%6+6*y,(x+5)%6+6*y,x+6*((y+1)%6),x+6*((y+5)%6)]}),m=BigInt(data.mask),occ=bits.map(b=>+(Boolean(b&m))),C=x=>{let a=bits.map(b=>+(Boolean(b&x)));return a.reduce((s,v,i)=>s+v*a[adj[i][0]]+v*a[adj[i][2]],0)};
 if(occ.reduce((s,x)=>s+x,0)!==13||C(m)!==3)throw Error("mask");
 // Direct full D4×translation images, no reuse of BFS generator.
 function orbit(x){let O=new Set();for(let tx=0;tx<6;tx++)for(let ty=0;ty<6;ty++)for(let a of [1,-1])for(let b of [1,-1])for(let swap of [false,true]){let z=0n;for(let i=0;i<36;i++)if(x&bits[i]){let u=i%6,v=i/6|0;if(swap)[u,v]=[v,u];let w=(a*u+tx+6)%6+6*((b*v+ty+6)%6);z|=bits[w]}O.add(z)}return O}
 let sets=data.low.map(r=>({index:r.index,C:r.C,s:orbit(BigInt(r.m))}));for(let i=0;i<sets.length;i++)if(C(BigInt(data.low[i].m))!==sets[i].C||sets[i].s.size!==data.low[i].size)throw Error("rep");
 let targets=[],hist=Array(7).fill(0);for(let i=0;i<36;i++)if(occ[i])for(let j of adj[i])if(!occ[j]){let x=m^bits[i]^bits[j],c=C(x),id=c<=2?sets.filter(r=>r.s.has(x)).map(r=>r.index):[],k=c<=2?(id.length===1?id[0]:null):c===3?"q3":"q4";if(k===null)throw Error("orbit target");targets.push({i,j,c,k});hist[c]++}
 // c can run 0..6; every actual fermion hop CAR has magnitude t=1, even periodic wrap. Use absolute comparison.
 let out=[];for(let a of data.candidates){let w=new Map(a.weights),s=targets.reduce((s,t)=>s+BigInt(typeof t.k==="number"?w.get(t.k):a[t.k]),0n),q=BigInt(a.q3);if(String(s)!==a.expected||125n*s<=5604n*q)throw Error("not failure");out.push({L:a.L,r:a.r,weighted:String(s),rawRow:[String(30n*q-s),String(q)]})}
 return {N:13,C:3,degree:targets.length,hist,rows:out,targets};
}
