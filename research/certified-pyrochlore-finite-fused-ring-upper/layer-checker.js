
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


function vecEngine(states,q,g){
 const n=16,N=65536,pop=Uint8Array.from({length:N},()=>0);for(let i=1;i<N;i++)pop[i]=pop[i>>1]+(i&1);
 let ranks=Array.from({length:17},()=>[]);for(let s=0;s<N;s++)ranks[pop[s]].push(s);
 let vectors=[],keys=new Map(),gcache=new Map(),hcache=new Map(),icache=new Map();
 function rawH(v,k){let w=new Float64Array(N);for(let s of ranks[k]){let sum=0;for(let [a,b] of g.internal){let diff=((s>>a)^(s>>b))&1;sum+=(diff?-1:1)*v[s];if(diff)sum+=2*v[s^(1<<a)^(1<<b)]}assert(Number.isSafeInteger(sum));w[s]=sum}return w}
 function add(name,v,k){let norm=0;for(let s of ranks[k]){assert(Number.isSafeInteger(v[s]));norm+=v[s]*v[s]}assert(Number.isSafeInteger(norm)&&norm>0);let id=vectors.length;vectors.push({v,k,norm,H:null,name});keys.set(name,id);return id}
 let base=new Float64Array(N);for(let i=0;i<states.length;i++)base[states[i]]=q[i];let id0=add("base",base,8);assert(id0===0);
 function applyOp(v,k,site,c){let z=new Float64Array(N),sbit=1<<site,d=c===1?1:c===2?-1:0;for(let s of ranks[k]){
 let bit=(s>>site)&1;if(c===0)z[s]+=bit?-v[s]:v[s];else if(c===1&&!bit)z[s|sbit]+=v[s];else if(c===2&&bit)z[s^sbit]+=v[s];
 }return{z,k:k+d}}
 function get(site,c,filt){let key=[site,c,filt].join(',');if(!keys.has(key)){
 let {z,k}=applyOp(base,8,site,c);if(filt){let h=rawH(z,k);for(let s of ranks[k])z[s]=h[s]+32*z[s]}
 add(key,z,k)
 }return keys.get(key)}
 function dot(a,b,k,limit){let d=0;for(let s of ranks[k])d+=a[s]*b[s];assert(Number.isSafeInteger(d)&&Math.abs(d)<=limit);return d}
 function safeNorm(a,b,factor){let br=a.norm+b.norm;assert(Number.isSafeInteger(br)&&br*factor<2**53);return br*factor}
 function gram(i,j){let a=vectors[i],b=vectors[j];if(a.k!==b.k)return 0;let key=i<j?i+','+j:j+','+i;if(!gcache.has(key))gcache.set(key,dot(a.v,b.v,a.k,safeNorm(a,b,1)));return gcache.get(key)}
 function hloc(i,j){let a=vectors[i],b=vectors[j];if(a.k!==b.k)return 0;let key=i<j?i+','+j:j+','+i;if(!hcache.has(key)){if(!b.H)b.H=rawH(b.v,b.k);hcache.set(key,dot(a.v,b.H,b.k,safeNorm(a,b,108)))}return hcache.get(key)}
 function ins(i,j,site,c){let a=vectors[i],b=vectors[j],d=c===1?1:c===2?-1:0;if(a.k!==b.k+d)return 0;let key=[i,j,site,c].join(',');if(!icache.has(key)){let limit=safeNorm(a,b,1),sum=0,bit=1<<site;for(let s of ranks[b.k]){let q=(s>>site)&1;if(c===0)sum+=a.v[s]*b.v[s]*(q?-1:1);else if(c===1&&!q)sum+=a.v[s|bit]*b.v[s];else if(c===2&&q)sum+=a.v[s^bit]*b.v[s]}assert(Number.isSafeInteger(sum)&&Math.abs(sum)<=limit);icache.set(key,sum)}return icache.get(key)}
 function stats(){return{vectors:vectors.length,gcache:gcache.size,hcache:hcache.size,icache:icache.size,maxNorm:Math.max(...vectors.map(x=>x.norm))}}
 return{get,gram,hloc,ins,stats,baseNorm:vectors[0].norm};
}
const spinTerms=[[0,0,1],[1,2,2],[2,1,2]];
function basis(m,seams,g,eng,filter){
 let B=[[{ops:Array(m).fill(0),c:1}]];
 for(let [a,b] of filter){
 let v=[];for(let [i,j] of seams)for(let [u,w] of g.seam)for(let [x,y,c] of spinTerms){
  let ops=Array(m).fill(0);ops[i]=eng.get(u,x,a);ops[j]=eng.get(w,y,b);v.push({ops,c});
 }B.push(v)
 }
 return B;
}
function matrix(A,B,m,seams,g,E){
 let G=0n,H=0n;const prod=(gs,i,j=-1)=>{let p=1n;for(let z=0;z<m;z++)if(z!==i&&z!==j){if(!gs[z])return 0n;p*=BigInt(gs[z])}return p};
 for(let a of A)for(let b of B){
  let gs=a.ops.map((o,i)=>E.gram(o,b.ops[i])),coef=BigInt(a.c*b.c),h=0n;G+=coef*prod(gs,-1);
  for(let i=0;i<m;i++){let p=prod(gs,i);if(p)h+=p*BigInt(E.hloc(a.ops[i],b.ops[i]))}
  for(let [i,j] of seams){let p=prod(gs,i,j);if(!p)continue;let v=0n;for(let [u,w] of g.seam)for(let [x,y,c] of spinTerms){
   let s=E.ins(a.ops[i],b.ops[i],u,x);if(!s)continue;let t=E.ins(a.ops[j],b.ops[j],w,y);if(t)v+=BigInt(c)*BigInt(s)*BigInt(t);
  }h+=p*v}
  H+=coef*h;
 }
 return{G,H};
}

function verifyLayer(I){
 let g=geo(3),E=vecEngine(I.states,I.q,g),base=E.hloc(0,0);assert(E.baseNorm===I.norm&&base===I.rawH);
 let rows=[];for(let R of [I.pair,...I.rings]){
  let B=basis(R.m,R.seams,g,E,R.filter),n=B.length,G=Array.from({length:n},()=>Array(n).fill(0n)),H=G.map(r=>r.slice());
  for(let i=0;i<n;i++)for(let j=i;j<n;j++){let x=matrix(B[i],B[j],R.m,R.seams,g,E);G[i][j]=G[j][i]=x.G;H[i][j]=H[j][i]=x.H}
  assert(JSON.stringify(G.map(x=>x.map(String)))===JSON.stringify(R.G)&&JSON.stringify(H.map(x=>x.map(String)))===JSON.stringify(R.H));
  for(let z of R.r){let q=z.q.map(BigInt),num=0n,den=0n;for(let i=0;i<q.length;i++)for(let j=0;j<q.length;j++){num+=q[i]*H[i][j]*q[j];den+=q[i]*G[i][j]*q[j]}assert(num===BigInt(z.num)&&den===BigInt(z.den)&&den>0n)}
  rows.push({m:R.m,seams:R.seams,filter:R.filter,dimensions:n,exact:true});
 }
 assert(JSON.stringify(I.alternateWordPair.G)===JSON.stringify(I.pair.G.slice(0,2).map(r=>r.slice(0,2)))&&JSON.stringify(I.alternateWordPair.H)===JSON.stringify(I.pair.H.slice(0,2).map(r=>r.slice(0,2))));
 return {baseNorm:E.baseNorm,baseRawH:base,rows,stats:E.stats(),wordPairExact:true};
}
if(typeof module!=='undefined')module.exports={verifyLayer};if(typeof require!=='undefined'&&require.main===module){if(process.argv.length!==3)throw Error('usage: node layer-checker.js layer-controls.json');console.log(JSON.stringify(verifyLayer(JSON.parse(require('fs').readFileSync(process.argv[2],'utf8'))),null,2))}
