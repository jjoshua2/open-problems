// Run in Node or hosted JS. No dependencies.
const result=(function(){function calc(L,W,nn,diag){
const n=L*W, full=(1<<n)-1, adj=Array.from({length:n},()=>[]), edges=[];
for(let y=0;y<W;y++)for(let x=0;x<L;x++)for(const [dx,dy,t] of [[1,0,0],[0,1,0],[1,1,1],[-1,1,1]]){let X=x+dx,Y=y+dy;if(X<0||X>=L||Y>=W)continue;let i=y*L+x,j=Y*L+X, w=t?diag:nn;edges.push([i,j,t]);if(w){let s=t?(x%2?-w:w):((x+y)%2?-w:w);adj[i].push([j,BigInt(s)]);adj[j].push([i,BigInt(-s)])}}
let memo=new Map([[0,1n]]), trans=0, misses=0, calls=0, tests=0;
function dp(U,D){calls++;let k=U+(D<<n);if(n===16)k=U+D*65536;if(memo.has(k))return memo.get(k);misses++;let i=31-Math.clz32(U&-U),z=0n;for(let [j,s] of adj[i]){tests++;if(D&(1<<j)){trans++;z+=s*dp(U^(1<<i),D^(1<<j));}}memo.set(k,z);return z;}
let polyMemo=new Map([[0,new Map([[0,1n]])]]), pCalls=0,pTerms=0,pTests=0,pStored=1;
function poly(R){pCalls++;if(polyMemo.has(R))return polyMemo.get(R);let i=31-Math.clz32(R&-R),P=new Map();for(let [j,s] of adj[i]){pTests++;if(!(R&(1<<j)))continue;for(let [m,v] of poly(R^(1<<i)^(1<<j))){pTerms+=2;for(let [k,t] of [[m|(1<<i),s*v],[m|(1<<j),-s*v]])P.set(k,(P.get(k)||0n)+t)}}for(let [k,v] of P)if(!v)P.delete(k);pStored+=P.size;polyMemo.set(R,P);return P;}
let polynomial=poly(full);
let all=[],a=new Map(), literal=new Map(), matchings=0, nodes=0, leaves=0, expansion=0;
for(let m=0;m<=full;m++){let c=0;for(let k=m;k;k&=k-1)c++;if(c===n/2){let v=dp(m,full^m);if(v)a.set(m,v)}}
function enumerate(R,pairs){nodes++;if(!R){matchings++;all.push(pairs);function expand(i,m,v){expansion++;if(i===pairs.length){leaves++;literal.set(m,(literal.get(m)||0n)+v);return;}let [x,y,s]=pairs[i];expand(i+1,m|(1<<x),v*s);expand(i+1,m|(1<<y),-v*s);}expand(0,0,1n);return;}let i=31-Math.clz32(R&-R);for(let [j,s] of adj[i])if(R&(1<<j))enumerate(R^(1<<i)^(1<<j),[...pairs,[i,j,s]]);}
enumerate(full,[]);for(let [m,v] of literal)if(v!==(a.get(m)||0n))throw Error('literal');for(let [m,v] of a)if(v!==literal.get(m))throw Error('literal missing');
for(let [m,v] of polynomial)if(v!==a.get(m))throw Error('poly');if(polynomial.size!==a.size)throw Error('poly size');
let Z=0n,H=[0n,0n],mom=0,flips=0; for(let [m,v] of a){let vv=v*v;Z+=vv;for(let [i,j,t] of edges){mom++;if(((m>>i)^(m>>j))&1){flips++;H[t]+=-vv+2n*v*(a.get(m^(1<<i)^(1<<j))||0n)}else H[t]+=vv;}}
let LZ=0n,LH=[0n,0n],negative=0,positive=0,pairEdges=0,nonzero=0,cycleHist={};
for(let A of all)for(let B of all){
let g=Array.from({length:n},()=>[]);let w=1n;for(let [i,j,s] of [...A,...B]){g[i].push(j);g[j].push(i);w*=s;}let color=Array(n).fill(-1),id=Array(n).fill(-1),c=0;
for(let i=0;i<n;i++)if(id[i]<0){let Q=[i];color[i]=0;id[i]=c;for(let k=0;k<Q.length;k++)for(let j of g[Q[k]]){if(id[j]<0){id[j]=c;color[j]=1-color[Q[k]];Q.push(j)}else if(color[j]===color[Q[k]])throw Error('cycle');}c++;}
for(let [i,j,s] of [...A,...B])if(!color[i])w=-w; // coefficient sign convention up=1, v=s when i up
let v=w*(1n<<BigInt(c));LZ+=v;if(v<0n)negative++;else positive++;cycleHist[c]=(cycleHist[c]||0)+1;
for(let [i,j,t] of edges){pairEdges++;if(id[i]===id[j]){nonzero++;LH[t]+=(color[i]===color[j]?3n:-3n)*v;}}
}
if(LZ!==Z||LH.some((x,i)=>x!==H[i]))throw Error('loop');
return {L,W,nn,diag,loop:{negative,positive,pairEdges,nonzero,cycleHist},edges:edges.length,support:a.size,Z:String(Z),H:H.map(String),memo:memo.size,trans,misses,calls,tests,matchings,nodes,leaves,expansion,mom,flips,pCalls,pTerms,pTests,pStored,pStates:polyMemo.size};
}
return [calc(2,3,1,1),calc(2,4,1,-2),calc(4,4,0,1),calc(4,4,1,1),calc(4,4,1,2),calc(4,4,1,-2)];})();
console.log(JSON.stringify(result,null,2));
