
const assert=(x,m)=>{if(!x)throw Error(m||'assert')};
function geo(L){
 const sh=[[0,0,0],[1,0,0],[0,1,0],[0,0,1]],e=[[0,0,0],[1,1,0],[0,1,1],[1,0,1]],mod=(x,m)=>(x%m+m)%m,id=(x,y,z,i)=>(((mod(z,L)*2+mod(y,2))*2+mod(x,2))*4+i);
 let E=new Map(),key=(a,b)=>a<b?a+','+b:b+','+a,degree=Array(16*L).fill(0),T=[];
 for(let z=0;z<L;z++)for(let y=0;y<2;y++)for(let x=0;x<2;x++)for(let type of [0,1]){
  let t=sh.map(([a,b,c],i)=>id(x-type*a,y-type*b,z-type*c,i));assert(new Set(t).size===4);T.push(t);
  for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){let a=t[i],b=t[j],k=key(a,b);assert(!E.has(k),'aliased bond');E.set(k,[a,b]);degree[a]++;degree[b]++}
 }
 assert(E.size===48*L&&degree.every(x=>x===6));
 // Alternative literal metric neighbors in doubled coordinates: r=2*sum n e + e_i; exact nearest squared distance2.
 let near=0;for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let dx=-2;dx<=2;dx++)for(let dy=-2;dy<=2;dy++)for(let dz=-2;dz<=2;dz++){
 let v=[0,1,2].map(k=>2*(dx*e[1][k]+dy*e[2][k]+dz*e[3][k])+e[j][k]-e[i][k]),nn=v.reduce((s,a)=>s+a*a,0)===2;
 let bond=i!==j&&((dx===0&&dy===0&&dz===0)||[dx,dy,dz].every((a,k)=>a===sh[i][k]-sh[j][k]));
 assert(nn===bond,'metric orientation');if(nn)near++;
 }
 assert(near===24);
 let internal=Array.from({length:L},()=>[]),seam=Array.from({length:L},()=>[]);
 for(let [a,b] of E.values()){let z=Math.floor(a/16),w=Math.floor(b/16),u=a%16,v=b%16;if(z===w)internal[z].push([u,v]);else if((z+1)%L===w)seam[z].push([u,v]);else if((w+1)%L===z)seam[w].push([v,u]);else throw Error('nonlocal seam')}
 const sorted=r=>JSON.stringify(r.map(x=>x.join(',')).sort());
 assert(internal.every(x=>x.length===36&&sorted(x)===sorted(internal[0]))&&seam.every(x=>x.length===12&&sorted(x)===sorted(seam[0])));
 return {N:16*L,bonds:E.size,T:T.length,internal:internal[0],seam:seam[0],all:[...E.values()],near};
}

const gcd=(a,b)=>{if(a<0n)a=-a;if(b<0n)b=-b;while(b)[a,b]=[b,a%b];return a},rat=(a,b)=>{assert(b>0n);let g=gcd(a,b);return[a/g,b/g]},add=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),str=a=>a.join('/');
function ceil(a,D=1000000000000n){let v=a[0]*D,q=v/a[1],r=v%a[1];return (q+(r>0n?1n:0n)).toString()+'/'+D.toString()}
function exactTile(q,edges,n){
 assert(q.n===n&&q.q.length===q.states.length);let states=Array.from({length:1<<n},(_,i)=>i).filter(i=>i.toString(2).replace(/0/g,'').length===n/2);assert(JSON.stringify(states)===JSON.stringify(q.states));
 let full=new Map(states.map((s,i)=>[s,BigInt(q.q[i])])),parity=(n/2)%2?-1n:1n;assert(BigInt(q.parity)===parity);
 let norm=0n,raw=0n,rows=0;for(let s of states){let v=full.get(s),diag=0n,w=0n;assert(v===parity*full.get(((1<<n)-1)^s));
  for(let [a,b] of edges){let diff=((s>>a)^(s>>b))&1;diag+=diff?-1n:1n;if(diff){let t=s^(1<<a)^(1<<b);assert(full.has(t));w+=2n*full.get(t);rows++}}
  norm+=v*v;raw+=v*(diag*v+w);
 }assert(norm===BigInt(q.norm)&&raw===BigInt(q.rawH)&&norm>0n);
 return {n,states:states.length,norm:norm.toString(),rawH:raw.toString(),energy:str(rat(raw,4n*norm)),directedFlips:rows,parity:parity.toString()};
}
function verify(witness){
 let rings=new Map();for(let q of witness.rings){let edges=Array.from({length:q.n},(_,i)=>[i,(i+1)%q.n]),d=exactTile(q,edges,q.n);rings.set(q.n,d)}
 let out=[];for(let c of witness.cases){
  let g=geo(c.N/16),whole=Array(c.N).fill(-1),coverage=Array(c.N).fill(0),key=(a,b)=>a<b?a+','+b:b+','+a,physical=new Set(g.all.map(x=>key(...x))),base=[0n,1n];
  for(let cyc of c.cover){assert([4,6].includes(cyc.length));let s=new Set(cyc);assert(s.size===cyc.length);for(let i of s){assert(i>=0&&i<c.N);coverage[i]++}let induced=g.all.filter(([a,b])=>s.has(a)&&s.has(b)),edges=new Set(cyc.map((a,i)=>key(a,cyc[(i+1)%cyc.length])));assert(induced.length===cyc.length&&induced.every(x=>edges.has(key(...x)))&&[...edges].every(x=>physical.has(x)));let r=rings.get(cyc.length);base=add(base,rat(BigInt(r.rawH),4n*BigInt(r.norm)))}
  assert(coverage.every(x=>x===1));let total=[0n,1n],tiles=[],internal=0;
  for(let [i,tile] of c.tiles.entries()){
   for(let s of tile.sites){assert(whole[s]===-1);whole[s]=i}
   let ix=new Map(tile.sites.map((s,i)=>[s,i])),ed=g.all.filter(([a,b])=>ix.has(a)&&ix.has(b)).map(([a,b])=>[ix.get(a),ix.get(b)]),listed=new Set(tile.edges.map(x=>key(...x)));
   assert(ed.length===listed.size&&ed.every(x=>listed.has(key(...x))),'actual full induced cluster edges');
   let m=exactTile(tile,ed,tile.n);internal+=ed.length;total=add(total,rat(BigInt(m.rawH),4n*BigInt(m.norm)));tiles.push({sites:tile.sites,edgeCount:ed.length,...m});
  }assert(whole.every(x=>x>=0));let cross=g.all.filter(([a,b])=>whole[a]!==whole[b]);assert(internal+cross.length===g.bonds&&g.all.every(([a,b])=>whole[a]===whole[b]||cross.some(([u,v])=>u===a&&v===b)));
  // Cross-block one-site moments identically zero by fixed rank / bit complement parity.
  // Full product normalized; energy exact sum of block Rayleigh ratios, crossing contribution zero.
  let E=rat(total[0],total[1]*BigInt(c.N)),E0=rat(base[0],base[1]*BigInt(c.N));assert(E[0]*E0[1]<E0[0]*E[1]);
  out.push({N:c.N,geo:{bonds:g.bonds,tetra:g.T,nearMetric:g.near,internalLayer:g.internal.length,seamLayer:g.seam.length},ringBaseline:str(E0),ringBaselineUpper:ceil(E0),energy:str(E),upper12:ceil(E),rawTotalUpper12:ceil(rat(total[0]*4n,total[1])),internal,cross:cross.length,tiles});
 }
 return {rings:[...rings.values()],cases:out};
}
if(typeof module!=='undefined')module.exports={verify};if(typeof require!=='undefined'&&require.main===module){if(process.argv.length!==3)throw Error('usage: node verify.js witness.json');console.log(JSON.stringify(verify(JSON.parse(require('fs').readFileSync(process.argv[2],'utf8'))),null,2))}
