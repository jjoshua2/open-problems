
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

function pairFilter(witness,sel){
 const base=verify(witness),pop=x=>{let z=0;for(;x;x&=x-1)z++;return z},par=x=>pop(x)&1,Cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),Z=[0,0,0,0,0],mul=(a,b)=>[a[0]^b[0],a[1]^b[1],a[2]^b[2],a[3]^b[3],(a[4]+b[4]+2*(par(a[1]&b[0])+par(a[3]&b[2])))%4];
 function p(i,t,slot){let a=Z.slice(),j=2*slot;if(t!==2)a[j]=1<<i;if(t!==0)a[j+1]=1<<i;if(t===1)a[4]=1;return a}
 function B(i,j,s,t){return [0,1,2].map(a=>mul(p(i,a,s),p(j,a,t)))}
 function local(tile){let q=tile.q.map(BigInt),states=tile.states,ix=new Int32Array(1<<tile.n).fill(-1),cache=new Map;for(let i=0;i<states.length;i++)ix[states[i]]=i;
 function ex(x,z){if(par(x&z))return 0n;let k=x+','+z;if(cache.has(k))return cache.get(k);let v=0n;for(let i=0;i<states.length;i++){let m=states[i],j=ix[m^x];if(x===0)v+=(par(m&z)?-1n:1n)*q[i]*q[i];else if(j>i)v+=(par(m&z)?-2n:2n)*q[i]*q[j]}cache.set(k,v);return v}
 assert(ex(0,0)===BigInt(tile.norm),'norm');return{ex,cache}}
 let results=[];
 for(let N of sel.N){let c=witness.cases.find(x=>x.N===N),g=geo(N/16),tiles=c.tiles,L=tiles.map(local),loc=Array(N).fill(null);tiles.forEach((t,i)=>t.sites.forEach((s,j)=>{assert(loc[s]===null,'duplicate');loc[s]=[i,j]}));assert(loc.every(Boolean),'cover');let links=new Map;
 for(let [u0,v0]of g.all){let u=u0,v=v0,[a,i]=loc[u],[b,j]=loc[v];if(a===b)continue;if(a>b){[a,b]=[b,a];[i,j]=[j,i];[u,v]=[v,u]}let k=a+','+b,arr=links.get(k)||[];arr.push({u,v,i,j});links.set(k,arr)}
 let E0=tiles.map(t=>rat(BigInt(t.rawH),BigInt(t.norm))),baseline=E0.reduce(add,[0n,1n]),old=base.cases.find(x=>x.N===N);assert(str(rat(baseline[0],baseline[1]*BigInt(4*N)))===old.energy,'baseline');
 let records=[];
 for(let [key,seams] of links){let [a,b]=key.split(',').map(Number);seams.sort((x,y)=>x.u-y.u||x.v-y.v);let H=[...tiles[a].edges.flatMap(([i,j])=>B(i,j,0,0)),...tiles[b].edges.flatMap(([i,j])=>B(i,j,1,1)),...seams.flatMap(({i,j})=>B(i,j,0,1))],n0=BigInt(tiles[a].norm)*BigInt(tiles[b].norm),pair0=add(E0[a],E0[b]),cache=new Map;
 function ex(w){if(w[4]&1)return 0n;let k=w.join();if(cache.has(k))return cache.get(k);let z=L[a].ex(w[0],w[1])*L[b].ex(w[2],w[3])*(w[4]===2?-1n:1n);cache.set(k,z);return z}
 let Ebase=H.reduce((s,w)=>s+ex(w),0n);assert(Cmp(rat(Ebase,n0),pair0)===0n,'pair baseline');
 // aggregate coefficients; O=dI−K, any operator W gives d² W − d{K,W} + KWK.
 function poly(K,W){let a=W.reduce((s,w)=>s+ex(w),0n),b=0n,c=0n;for(let w of W)for(let s of K){b+=ex(mul(s,w))+ex(mul(w,s));for(let t of K)c+=ex(mul(mul(s,w),t))}return [a,b,c]}
 let choices={};
 for(let mode of sel.modes){let take=mode==='one'?1:mode==='two'?2:seams.length,selected=seams.slice(0,take),K=selected.flatMap(({i,j})=>B(i,j,0,1)),pn=poly(K,[Z]),pe=poly(K,H);if(mode==='one')assert(pn[2]===3n*pn[0]-pn[1],'B square');assert(pn[0]===n0&&pn[1]===0n&&pe[0]===Ebase,'poly');
 let values=sel.den.map(dd=>{let d=BigInt(dd),calc=([x,y,z])=>d*d*x-d*y+z,n=calc(pn),e=calc(pe);assert(n>0n,'norm');let u=rat(e,n),gain=sub(pair0,u);return{den:dd,norm:String(n),energyNum:String(e),energy:u.map(String),gain:gain.map(String)}});
 choices[mode]={selected,polyNorm:pn.map(String),polyEnergy:pe.map(String),values,best:values.reduce((x,y)=>Cmp(x.gain.map(BigInt),y.gain.map(BigInt))>=0n?x:y)};
 }
 records.push({a,b,seams,choices});
 }
 function matching(mode){let memo=new Map,full=(1<<tiles.length)-1;function dp(mask){if(!mask)return{gain:[0n,1n],pairs:[]};if(memo.has(mask))return memo.get(mask);let a=0;while(!(mask>>a&1))a++;let rem=mask^(1<<a),best=dp(rem);for(let r of records)if(r.a===a&&(rem>>r.b&1)){let candidates=mode==='any'?sel.modes.map(m=>({mode:m,...r.choices[m].best})):[{mode,...r.choices[mode].best}],b=candidates.reduce((x,y)=>Cmp(x.gain.map(BigInt),y.gain.map(BigInt))>=0n?x:y),tail=dp(rem^(1<<r.b)),v=add(b.gain.map(BigInt),tail.gain);if(Cmp(v,best.gain)>0n)best={gain:v,pairs:[{a,b:r.b,...b},...tail.pairs]};}
 memo.set(mask,best);return best}let v=dp(full),raw=sub(baseline,v.gain),site=rat(raw[0],raw[1]*BigInt(4*N)),pairs=v.pairs,within=old.internal+pairs.reduce((s,p)=>s+records.find(r=>r.a===p.a&&r.b===p.b).seams.length,0);assert(new Set(pairs.flatMap(p=>[p.a,p.b])).size===2*pairs.length,'matching');return{mode,pairs,gain:v.gain.map(String),site:str(site),siteUpper:ceil(site),rawTotal:ceil(raw),inside:within,outside:g.bonds-within,cache:memo.size}}
 let modes=[...sel.modes,'any'].map(matching);results.push({N,base:old.energy,baselineUpper:old.upper12,priorInternal:old.internal,priorCross:old.cross,localCache:L.map(x=>x.cache.size),records,modes});
 }
 return results;
}