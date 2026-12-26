function geom(){let off=[[2,0],[1,1],[-1,1],[-2,0],[-1,-1],[1,-1]],cent=[[0,0],[3,1],[0,2],[-3,1],[-3,-1],[0,-2],[3,-1]],verts=[],map=new Map(),faces=cent.map(([x,y])=>off.map(([a,b])=>{let k=(x+a)+","+(y+b);if(!map.has(k)){map.set(k,verts.length);verts.push([x+a,y+b])}return map.get(k)}));let edges=new Map();for(let F of faces)for(let i=0;i<6;i++){let a=F[i],b=F[(i+1)%6],k=Math.min(a,b)+","+Math.max(a,b);edges.set(k,(edges.get(k)||0)+1)}let el=[...edges.keys()].map(k=>k.split(",").map(Number));if(verts.length!==24||el.length!==30)throw Error("geometry");for(let i=0;i<24;i++)for(let j=i+1;j<24;j++){let dx=verts[i][0]-verts[j][0],dy=verts[i][1]-verts[j][1];if((dx*dx+3*dy*dy===4)!==edges.has(i+","+j))throw Error("metric")}return {verts,faces,edges:el,counts:Object.fromEntries(edges)}}

function verify(kind, W){
 let g=geom(),patches=[],C={};
 if(kind==="pair"){
 for(let i=0;i<7;i++)for(let j=i+1;j<7;j++){let a=g.faces[i],b=g.faces[j];if(a.filter(k=>b.includes(k)).length!==2)continue;let F=[...new Set([...a,...b])],e=g.edges.filter(([u,v])=>F.includes(u)&&F.includes(v));if(F.length!==10||e.length!==11)throw Error("patch");patches.push({F,e});for(let [u,v] of e){let k=u+","+v;C[k]=(C[k]||0)+1}}
 }else{for(let F of g.faces){let e=F.map((i,k)=>[i,F[(k+1)%6]]);patches.push({F,e})}C=g.counts}
 let den=kind==="pair"?120:2,scale=BigInt(den)*6000000n;let count=new Map(),seen=new Set(),checks=0,rows=[];
 for(let {F,e} of patches)for(let [u,v] of e){let k=Math.min(u,v)+","+Math.max(u,v),c=C[k];if(den%c)throw Error("cover denom");count.set(k,(count.get(k)||0)+den/c)}
 if(count.size!==30||[...count.values()].some(x=>x!==den))throw Error("literal cover");
 function local(F,E,m,key){if(seen.has(key))return BigInt(W.cache[key].up);let s=W.cache[key];if(!s)throw Error("missing local");let o=F.filter(i=>!(m>>i&1)),n=o.length,ind=new Map(o.map((v,i)=>[v,i])),e=E.filter(([i,j,w])=>ind.has(i)&&ind.has(j)).map(([i,j,w])=>[ind.get(i),ind.get(j),BigInt(w)]),states=[],ix=new Map();for(let i=0;i<1<<n;i++){let p=0;for(let u=i;u;u&=u-1)p++;if(p===Math.floor(n/2)){ix.set(i,states.length);states.push(i)}}let v=s.v.map(BigInt);if(v.length!==states.length||s.n!==n||s.states!==states.length||v.some(x=>x<=0n))throw Error("sector");let max=0n;
 for(let k=0;k<v.length;k++){let m=states[k],z=0n;for(let [i,j,w] of e)if(((m>>i)^(m>>j))&1)z+=w*(v[k]+v[ix.get(m^(1<<i)^(1<<j))]);let hi=(z*1000000n+v[k]-1n)/v[k];if(hi>max)max=hi;checks++}if(max!==BigInt(s.up))throw Error("local endpoint");seen.add(key);return max;
 }
 for(let h of [1,2]){let masks=[];for(let i=0;i<24;i++)if(h===1)masks.push(1<<i);else for(let j=i+1;j<24;j++)masks.push((1<<i)|(1<<j));let idx=new Map(masks.map((m,i)=>[m,i])),s=W.rows.find(r=>r.h===h),v=s.v.map(BigInt),max=0n;if(v.length!==masks.length||v.some(x=>x<=0n))throw Error("joint");
 for(let k=0;k<masks.length;k++){let m=masks[k],d=0n;for(let {F,e} of patches){let E=e.map(([u,v])=>[u,v,den/C[Math.min(u,v)+","+Math.max(u,v)]]),key=kind==="pair"?F.map(i=>(m>>i)&1).join("")+":"+E.map(([u,v,w])=>[F.indexOf(u),F.indexOf(v),w]).join(";"):F.map(i=>(m>>i)&1).join("")+":"+F.map((i,k)=>C[Math.min(i,F[(k+1)%6])+","+Math.max(i,F[(k+1)%6])]).join("");d+=local(F,E,m,key)}
 if(d!==BigInt(s.d[k]))throw Error("joint diagonal");let z=d*v[k],cnt=0;for(let [i,j] of g.edges)if(((m>>i)^(m>>j))&1){let t=idx.get(m^(1<<i)^(1<<j));if(t===undefined)throw Error("hop");z+=scale*v[t];cnt++}let hi=(z+v[k]-1n)/v[k];if(hi>max)max=hi;}
 if(max!==BigInt(s.up))throw Error("joint endpoint");let prior=h===1?9111316272n:11035483210n;
 let pass=max*1000000000n<prior*scale;rows.push({h,masks:masks.length,num:String(-max),den:String(scale),strict:pass});}
 if(seen.size!==Object.keys(W.cache).length)throw Error("unused witness");return {kind,patches:patches.length,localWitnesses:seen.size,checks,rows};
}
