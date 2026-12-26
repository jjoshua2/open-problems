function audit(F){
const G=JSON.parse(F['geometry.json']).g, V=G.verts, E=[], adj=V.map(()=>[]);
for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++){const [x,y]=V[i],[u,v]=V[j];if((x-u)**2+3*(y-v)**2===4){E.push([i,j]);adj[i].push(j);adj[j].push(i)}}
const assert=(p,s)=>{if(!p)throw Error(s)},key=(a,b)=>[Math.min(a,b),Math.max(a,b)].join(',');
assert(V.length===24&&new Set(V.map(String)).size===24&&E.length===30,'metric');
const cycles=new Map();
function dfs(path){if(path.length===6){if(adj[path[5]].includes(path[0])){const k=[...path].sort((a,b)=>a-b).join(',');cycles.set(k,path)}return}for(const j of adj[path.at(-1)])if(j>path[0]&&!path.includes(j))dfs([...path,j])}
for(let i=0;i<24;i++)dfs([i]);
assert(cycles.size===7&&G.faces.every(f=>cycles.has([...f].sort((a,b)=>a-b).join(','))),'face census');
let degree=adj.reduce((a,b)=>(a[b.length]=(a[b.length]||0)+1,a),{});
let out=[];
for(const kind of ['pair','single']){
 const P=[],counts=new Map(),den=kind==='pair'?120:2;
 for(let i=0;i<7;i++)for(let j=i;j<7;j++){
 if(kind==='single'?i!==j:(i===j||G.faces[i].filter(x=>G.faces[j].includes(x)).length!==2))continue;
 const sites=[...new Set([...G.faces[i],...G.faces[j]])], es=E.filter(([a,b])=>sites.includes(a)&&sites.includes(b));
 assert(sites.length===(kind==='pair'?10:6)&&es.length===(kind==='pair'?11:6),'induced patches');
 P.push({sites,es});for(const [a,b] of es)counts.set(key(a,b),(counts.get(key(a,b))||0)+1);
 }
 assert(P.length===(kind==='pair'?12:7)&&counts.size===30,'coverage');
 const cache=Object.assign({},...Object.keys(F).filter(k=>k.startsWith(kind+'-local-')).map(k=>JSON.parse(F[k]))), verified=new Map(), localStats={nrows:0,minMargin:null,transitions:0};
 // Decode witness keys directly, rather than building spin rows by XOR.
 for(const [K,w] of Object.entries(cache)){
 const [holes,edgeText]=K.split(':'), occ=[...holes].map((s,i)=>s==='0'?i:-1).filter(i=>i>=0), n=occ.length;
 const raw=kind==='pair'?edgeText.split(';').map(s=>s.split(',').map(Number)):edgeText.split('').map((c,i)=>[i,(i+1)%6,den/Number(c)]);
 const edges=raw.filter(([a,b])=>occ.includes(a)&&occ.includes(b)).map(([a,b,c])=>[occ.indexOf(a),occ.indexOf(b),BigInt(c)]);
 let states=[];for(let v=0;v<2**n;v++){let bits=v.toString(2).padStart(n,'0').split('').reverse();if(bits.filter(x=>x==='1').length===Math.floor(n/2))states.push(bits.join(''))}
 const index=new Map(states.map((s,i)=>[s,i])), q=w.v.map(x=>{assert(Number.isSafeInteger(x)&&x>0,'q');return BigInt(x)}), up=BigInt(w.up);
 assert(n===w.n&&q.length===states.length&&q.length===w.states,'sector');
 let min=null,tight=false;
 for(let i=0;i<states.length;i++){
 const s=states[i];let aq=0n;
 for(const [a,b,c] of edges)if(s[a]!==s[b]){let t=s.split('');[t[a],t[b]]=[t[b],t[a]];const j=index.get(t.join(''));assert(j!==undefined,'swap');aq+=c*(q[i]+q[j]);localStats.transitions++}
 const margin=up*q[i]-1000000n*aq;assert(margin>=0n,'row PSD');if(margin<q[i])tight=true;if(min===null||margin<min)min=margin;localStats.nrows++;
 }
 assert(tight,'directed endpoint tight');if(localStats.minMargin===null||min<localStats.minMargin)localStats.minMargin=min;
 // canonical key allows independently sorted physical edges; preserve site ordering.
 const canon=holes+':'+raw.map(([a,b,c])=>[Math.min(a,b),Math.max(a,b),c].join(',')).sort().join(';');
 if(verified.has(canon))assert(verified.get(canon)===up,'duplicate key');verified.set(canon,up);
 }
 const seen=new Set(), rows=[];
 for(const w of JSON.parse(F[kind+'-joint.json'])){
 const h=w.h, masks=[];for(let i=0;i<24;i++){if(h===1)masks.push([i]);else for(let j=i+1;j<24;j++)masks.push([i,j])}
 const idx=new Map(masks.map((a,i)=>[String(a),i])),q=w.v.map(x=>{assert(Number.isSafeInteger(x)&&x>0,'joint q');return BigInt(x)}),up=BigInt(w.up),scale=6000000n*BigInt(den);
 let min=null,tight=false,links=0;
 for(let i=0;i<masks.length;i++){const mask=masks[i],H=new Set(mask);let d=0n;
 for(const p of P){
 const holes=p.sites.map(x=>H.has(x)?'1':'0').join(''), raw=p.es.map(([a,b])=>[p.sites.indexOf(a),p.sites.indexOf(b),den/counts.get(key(a,b))]);
 const canon=holes+':'+raw.map(([a,b,c])=>[Math.min(a,b),Math.max(a,b),c].join(',')).sort().join(';');
 assert(verified.has(canon),'missing coverage key');seen.add(canon);d+=verified.get(canon);
 }
 assert(d===BigInt(w.d[i]),'diagonal');
 let z=d*q[i];for(const vacant of mask)for(const occ of adj[vacant])if(!H.has(occ)){let next=mask.map(x=>x===vacant?occ:x).sort((a,b)=>a-b);let j=idx.get(String(next));assert(j!==undefined&&j!==i,'fiber adjacency');z+=scale*q[j];links++}
 const margin=up*q[i]-z;assert(margin>=0n,'joint PSD');if(margin<q[i])tight=true;if(min===null||margin<min)min=margin;
 }
 assert(tight,'joint endpoint tight');rows.push({h,masks:masks.length,directedLinks:links,minMargin:String(min),num:String(-up),den:String(scale),strict:up*1000000000n<(h===1?9111316272n:11035483210n)*scale})
 }
 assert(seen.size===verified.size,'unused');
 const incidence={};for(const c of counts.values())incidence[c]=(incidence[c]||0)+1;
 out.push({kind,degree,cycles:cycles.size,patches:P.length,incidence,localKeys:Object.keys(cache).length,canonicalKeys:verified.size,localStats:{...localStats,minMargin:String(localStats.minMargin)},rows});
}
return out
}