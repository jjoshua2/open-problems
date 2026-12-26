function audit(F){
const assert=(p,s)=>{if(!p)throw Error(s)}, big=x=>{assert(typeof x==='string'||Number.isSafeInteger(x),'integer');return BigInt(x)},gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a<0n?-a:a},add=([a,b],[c,d])=>{let x=a*d+b*c,y=b*d,g=gcd(x,y);return [x/g,y/g]},mul=([a,b],c,d=1n)=>add([0n,1n],[a*c,b*d]);
function geometry(L){const N=2*L, adj=Array.from({length:N},()=>[]),edges=[];for(let a=0;a<N;a++)for(let b=a+1;b<N;b++){let da=Math.floor(a/2),db=Math.floor(b/2),d=db-da;if(da===db||a%2===b%2&&(d===1||d===L-1)){edges.push([a,b]);adj[a].push(b);adj[b].push(a)}}assert(edges.length===3*L&&adj.every(a=>a.length===3),'ladder');return {N,adj,edges}}
function masks(N){let a=[];for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)a.push([i,j]);return a}
function local(k,pattern,q0,rung,leg){
 let occ=[...pattern].map((s,i)=>s==='0'?i:-1).filter(i=>i>=0),n=occ.length,states=[];
 for(let i=0;i<2**n;i++){let b=i.toString(2).padStart(n,'0').split('').reverse().join('');if([...b].filter(x=>x==='1').length===Math.floor(n/2))states.push(b)}
 let q=q0.map(big),idx=new Map(states.map((s,i)=>[s,i]));assert(q.length===states.length&&q.every(x=>x>0n),'local q');
 let edges=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){let i=occ[a],j=occ[b];if(Math.floor(i/2)===Math.floor(j/2))edges.push([a,b,BigInt(rung)]);else if(j-i===2)edges.push([a,b,BigInt(leg)])}
 let aq=q.map(()=>0n),energy=0n,norm=q.reduce((s,x)=>s+x*x,0n);
 for(let i=0;i<states.length;i++)for(let [a,b,w] of edges){if(states[i][a]===states[i][b])continue;let x=states[i].split('');[x[a],x[b]]=[x[b],x[a]];let j=idx.get(x.join(''));assert(j!==undefined,'swap');if(i<j){let qsum=q[i]+q[j];aq[i]+=w*qsum;aq[j]+=w*qsum;energy-=w*qsum*qsum}}
 let up=0n;for(let i=0;i<q.length;i++){let z=(aq[i]*1000000n+q[i]-1n)/q[i];if(z>up)up=z}
 return {energy,norm,up,checks:q.length}
}
let out={transfer:[],obstruction:[]};
for(let [name,raw] of Object.entries(F)){
 if(name.startsWith('transfer-')){
 let W=JSON.parse(raw),{L,k}=W,{N,adj,edges}=geometry(L),ms=masks(N),idx=new Map(ms.map((a,i)=>[String(a),i])),D=4000000n*BigInt(k*(k-1)),cover=new Map(),P=[];
 for(let t=0;t<L;t++){let sites=[];for(let j=0;j<k;j++){let i=(t+j)%L;sites.push(2*i,2*i+1)}P.push(sites);for(let [a,b] of edges)if(sites.includes(a)&&sites.includes(b)){let w=Math.floor(a/2)===Math.floor(b/2)?k-1:k;cover.set(String([a,b]),(cover.get(String([a,b]))||0)+w)}}
 assert(cover.size===edges.length&&[...cover.values()].every(x=>x===k*(k-1)),'cover');
 let C=new Map(),checks=0;for(let [p,s] of Object.entries(W.cache)){let r=local(k,p,s.v,k-1,k);assert(r.up===big(s.up),'local endpoint');C.set(p,r.up);checks+=r.checks}
 let used=new Set(),q=W.rows.v.map(big),max=0n,links=0;
 for(let i=0;i<ms.length;i++){let h=ms[i],d=0n;for(let p of P){let key=p.map(x=>h.includes(x)?'1':'0').join('');assert(C.has(key),'pattern');used.add(key);d+=C.get(key)}assert(d===big(W.rows.d[i]),'diagonal');let z=d*q[i];for(let a of h)for(let b of adj[a])if(!h.includes(b)){let j=idx.get(String(h.map(x=>x===a?b:x).sort((a,b)=>a-b)));assert(j!==undefined,'neighbor');z+=D*q[j];links++}let u=(z+q[i]-1n)/q[i];if(u>max)max=u}
 assert(used.size===C.size&&max===big(W.up)&&D===big(W.den),'endpoint');let a=L===11?105773n:606069n,b=L===11?8000n:40000n;assert(max*b>a*D,'nonwin');out.transfer.push({L,k,masks:ms.length,keys:C.size,checks,links,num:String(-max),den:String(D)});
 }else if(name.startsWith('obstruction-')){
 let W=JSON.parse(raw),{L,ks}=W,{N,adj,edges}=geometry(L),ms=masks(N),P=[],cur=0;for(let k of ks){P.push(Array.from({length:2*k},(_,i)=>cur+i));cur+=2*k}assert(cur===N,'partition');
 let cross=edges.filter(([a,b])=>!P.some(p=>p.includes(a)&&p.includes(b)));assert(cross.length===2*ks.length,'cross');
 let C=new Map(),checks=0;for(let [key,s] of Object.entries(W.cache)){let [k,m]=key.split(':').map(Number),p=m.toString(2).padStart(2*k,'0').split('').reverse().join(''),r=local(k,p,s.q,1,1);assert(r.energy===big(s.H)&&r.norm===big(s.N),'quadratic form');C.set(key,[r.energy,4n*r.norm]);checks+=r.checks}
 // Explicit literal expectation over all masks. Aggregate exact integer counts, not hypergeometric formula.
 let counts=new Map(),hop=0n,crossOcc=0n;for(let h of ms){for(let a of h)hop-=BigInt(adj[a].filter(b=>!h.includes(b)).length);for(let [a,b] of cross)if(!h.includes(a)&&!h.includes(b))crossOcc++;
 for(let p of P){let mask=p.reduce((s,x,i)=>s+(h.includes(x)?2**i:0),0),key=p.length/2+':'+mask;assert(C.has(key),'local pattern');counts.set(key,(counts.get(key)||0n)+1n)}
 }
 assert(counts.size===C.size,'unused');let H=[-crossOcc,8n*BigInt(ms.length)],K=[hop,BigInt(ms.length)];
 for(let [key,c] of counts)H=add(H,mul(C.get(key),c,BigInt(ms.length)));
 let total=add(H,K);assert(total.map(String).join()===W.upper.join(),'upper');let a=L===11?105773n:606069n,b=L===11?8000n:40000n;assert(total[0]*b<-a*total[1],'obstruction');out.obstruction.push({L,ks,checks,keys:C.size,hop:String(hop),crossOcc:String(crossOcc),num:String(total[0]),den:String(total[1])})
 }
}
return out
}