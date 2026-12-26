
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
function layer(){
 let g=geo(3),edges=g.internal,n=16,states=Array.from({length:1<<n},(_,i)=>i).filter(x=>x.toString(2).replace(/0/g,'').length===8),d=states.length,ix=new Int32Array(1<<n);ix.fill(-1);states.forEach((s,i)=>ix[s]=i);
 let diag=new Int16Array(d),off=Array.from({length:d},()=>[]);for(let i=0;i<d;i++){let s=states[i];for(let [a,b] of edges){let diff=((s>>a)^(s>>b))&1;diag[i]+=diff?-1:1;if(diff)off[i].push(ix[s^(1<<a)^(1<<b)])}}
 const apply=v=>{let w=new Float64Array(d);for(let i=0;i<d;i++){let x=diag[i]*v[i];for(let j of off[i])x+=2*v[j];w[i]=x}return w};
 const dot=(v,w)=>v.reduce((a,x,i)=>a+x*w[i],0),norm=v=>Math.sqrt(dot(v,v)),normalize=v=>{let n=norm(v);return v.map(x=>x/n)};
 function seed(pairing){return Float64Array.from(states,s=>{let x=1;for(let c=0;c<4;c++)for(let [a,b] of pairing){let u=(s>>(4*c+a))&1,v=(s>>(4*c+b))&1;if(u===v)return 0;x*=u?1:-1}return x})}
 const q0=seed([[0,1],[2,3]]);
 let out=[];for(let pair of [[[0,1],[2,3]],[[0,2],[1,3]],[[0,3],[1,2]]]){
  let v=normalize(seed(pair));for(let it=0;it<180;it++){let w=apply(v);for(let i=0;i<d;i++)w[i]=36*v[i]-w[i];v=normalize(w);if([20,60,120,179].includes(it))out.push({pair,it:it+1,E:dot(v,apply(v))/64});}
  // exact integer rounded q preserving bit complement (power map and symmetry theoretically preserve; enforce).
  let mx=v.reduce((a,b)=>Math.max(a,Math.abs(b)),0),q=new Int32Array(d);for(let i=0;i<d;i++){let j=ix[65535^states[i]];q[i]=Math.round((v[i]+v[j])/2*4096/mx)}
  let w=apply(q),E=dot(q,w)/dot(q,q)/64;out.push({pair,final:E,q:Array.from(q),norm:dot(q,q),rawH:dot(q,w)});
 }
 return {g,d,states,results:out};
}

function rings(g){
 let N=g.N,adj=Array.from({length:N},()=>new Set());for(let [a,b] of g.all){adj[a].add(b);adj[b].add(a)}
 let out=[],seen=new Set();for(let s=0;s<N;s++){
  function dfs(path){let u=path.at(-1);for(let v of adj[u]){
   if(v<=s||path.includes(v))continue;
   let chord=path.slice(1,-1).some(i=>adj[v].has(i));if(chord)continue;
   if(path.length>=2&&adj[v].has(s)){let z=path.length+1;if([4,6,8].includes(z)){let p=[...path,v];if(p[1]<p.at(-1)){let key=p.slice().sort((a,b)=>a-b).join(',');if(!seen.has(key)){seen.add(key);out.push(p)}}}continue;}
   if(path.length<7)dfs([...path,v]);
  }}
  dfs([s])
 }
 return out;
}
function coverRings(g,limit=300000){
 let all=rings(g),N=g.N,cys=all.filter(x=>x.length<=6).map(p=>({p,m:p.reduce((s,i)=>s|(1n<<BigInt(i)),0n)})),by=Array.from({length:N},()=>[]);for(let i=0;i<cys.length;i++)for(let j of cys[i].p)by[j].push(i);for(let l of by)l.sort((a,b)=>cys[a].p.length-cys[b].p.length);
 let full=(1n<<BigInt(N))-1n,best=null,nodes=0;
 function dfs(mask,path,four,remaining){
  if(++nodes>limit)return;if(mask===full){if(!best||four>best.four)best={four,path:path.slice()};return}
  if(best&&four+remaining<=best.four)return;
  let choices=null;for(let i=0;i<N;i++)if(!(mask&(1n<<BigInt(i)))){let r=by[i].filter(j=>(mask&cys[j].m)===0n);if(choices===null||r.length<choices.length)choices=r;if(!r.length)return;}
  for(let i of choices){let c=cys[i];dfs(mask|c.m,[...path,i],four+(c.p.length===4?4:0),remaining-c.p.length);if(nodes>limit)break}
 }
 dfs(0n,[],0,N);return {N,counts:[4,6,8].map(k=>all.filter(x=>x.length===k).length),nodes,best:best?{four:best.four,rings:best.path.map(i=>cys[i].p)}:null}
}

function localTrial(n,edges,seed,steps=180){
 const states=Array.from({length:1<<n},(_,i)=>i).filter(s=>s.toString(2).replace(/0/g,'').length===n/2),d=states.length,ix=new Int32Array(1<<n);ix.fill(-1);states.forEach((s,i)=>ix[s]=i);let diag=new Int16Array(d),off=Array.from({length:d},()=>[]);
 for(let i=0;i<d;i++){let s=states[i];for(let [a,b] of edges){let diff=((s>>a)^(s>>b))&1;diag[i]+=diff?-1:1;if(diff)off[i].push(ix[s^(1<<a)^(1<<b)])}}
 const apply=v=>{let w=new Float64Array(d);for(let i=0;i<d;i++){let x=diag[i]*v[i];for(let j of off[i])x+=2*v[j];w[i]=x}return w},dot=(v,w)=>v.reduce((s,x,i)=>s+x*w[i],0);
 let v=Float64Array.from(states,seed),N=Math.sqrt(dot(v,v));assert(N>0);for(let i=0;i<d;i++)v[i]/=N;
 for(let it=0;it<steps;it++){let w=apply(v),norm=0;for(let i=0;i<d;i++){w[i]=edges.length*v[i]-w[i];norm+=w[i]*w[i]}norm=Math.sqrt(norm);for(let i=0;i<d;i++)w[i]/=norm;v=w}
 let mx=v.reduce((s,x)=>Math.max(s,Math.abs(x)),0),parity=(n/2)%2?-1:1,q=Int32Array.from(states,(s,i)=>Math.round((v[i]+parity*v[ix[(1<<n)-1-s]])/2*4096/mx)),full=new Int32Array(1<<n);for(let i=0;i<d;i++)full[states[i]]=q[i];
 assert(states.every((s,i)=>q[i]===parity*full[(1<<n)-1-s]));
 let rawH=dot(q,apply(q)),norm=dot(q,q);assert(Number.isSafeInteger(rawH)&&Number.isSafeInteger(norm)&&norm>0);
 return{n,edges,states,q:Array.from(q),full:Array.from(full),E:rawH/(4*norm),rawH,norm,parity};
}
function ringSeed(n){let edges=Array.from({length:n},(_,i)=>[i,(i+1)%n]);let seed=s=>{let p=1;for(let i=0;i<n;i+=2){let a=(s>>i)&1,b=(s>>(i+1))&1;if(a===b)return 0;p*=a?1:-1}return p};return localTrial(n,edges,seed,180)}
function ringPairs(g,cover,rings){
 const n=cover.length, all=[],E0=cover.map(p=>rings[p.length].E),selected={};
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const sites=[...cover[i],...cover[j]],ix=new Map(sites.map((s,k)=>[s,k])),ed=g.all.filter(([a,b])=>ix.has(a)&&ix.has(b)).map(([a,b])=>[ix.get(a),ix.get(b)]),seam=ed.length-cover[i].length-cover[j].length;if(!seam)continue;
  const a=rings[cover[i].length],b=rings[cover[j].length],k=a.n,seed=s=>a.full[s&((1<<k)-1)]*b.full[s>>k];
  let q=localTrial(sites.length,ed,seed,180);let gain=q.E-E0[i]-E0[j];all.push({i,j,seam,E:q.E,gain,rawH:q.rawH,norm:q.norm});selected[i+','+j]={...q,sites,i,j}
 }
 const M=new Map(all.map(x=>[x.i+','+x.j,x])),memo=new Map([[0,{E:0,pairs:[]}]]);function solve(mask){if(memo.has(mask))return memo.get(mask);let i=0;while(!((mask>>i)&1))i++;let rem=mask^(1<<i),base=solve(rem),best={E:base.E+E0[i],pairs:[[i],...base.pairs]};for(let j=i+1;j<n;j++)if((rem>>j)&1){let c=M.get(i+','+j);if(!c)continue;let r=solve(rem^(1<<j)),v=c.E+r.E;if(v<best.E)best={E:v,pairs:[[i,j],...r.pairs]}}memo.set(mask,best);return best}
 let best=solve((1<<n)-1),tiles=best.pairs.map(p=>p.length===1?{sites:cover[p[0]],...rings[cover[p[0]].length],ring:p[0]}:selected[p.join(',')]);let uniq=new Set(tiles.flatMap(x=>x.sites));assert(uniq.size===g.N&&tiles.reduce((a,x)=>a+x.sites.length,0)===g.N);
 // exact sum of physical block Rayleigh bounds (all cross-block single site means zero).
 let den=1n,num=0n;for(let q of tiles){let b=4n*BigInt(q.norm);num=num*b+BigInt(q.rawH)*den;den*=b}
 return{N:g.N,ringProduct:E0.reduce((a,b)=>a+b,0)/g.N,E:best.E/g.N,num:num.toString(),den:(den*BigInt(g.N)).toString(),candidateRows:all,pairs:best.pairs,tiles,memo:memo.size};
}

function propose(){let rs={4:ringSeed(4),6:ringSeed(6)};return {layer:layer(),cover:[3,4,6].map(L=>coverRings(geo(L),150000)),paired:[3,4,6].map(L=>{let g=geo(L),c=coverRings(g,150000);return ringPairs(g,c.best.rings,rs)})}}
