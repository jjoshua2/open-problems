function independentRanks(data){
const L=8,N=64,mod=x=>(x%8+8)%8,bit=i=>1n<<BigInt(i),mask=A=>A.reduce((s,i)=>s|bit(i),0n),trans=(A,dx,dy)=>A.map(i=>mod(i%8+dx)+8*mod(Math.floor(i/8)+dy));
let boxes=[];for(let y=0;y<L;y++)for(let x=0;x<L;x++)boxes.push(mask(Array.from({length:16},(_,i)=>mod(x+i%4)+8*mod(y+(i>>2)))));
const all=(k,fn)=>{let a=[];function rec(i){if(a.length===k){fn(a.slice());return}for(let j=i;j<=N-(k-a.length);j++){a.push(j);rec(j+1);a.pop()}}rec(0)};
const out=[];for(let d of data){let k=d.d-1,owner=new Map,orbitCount=0,sizes=[];
all(k,A=>{let b=mask(A);if(owner.has(b))return;let S=new Set;for(let dx=0;dx<L;dx++)for(let dy=0;dy<L;dy++)S.add(mask(trans(A,dx,dy)));for(let x of S){if(owner.has(x))throw Error("overlap");owner.set(x,orbitCount)}sizes.push(S.size);orbitCount++});
if(orbitCount!==d.M)throw Error("orbit count");let order=[];for(let name of d.names){let a=Array(k);for(let j=k-1;j>=0;j--){a[j]=name%64;name=Math.floor(name/64)}if(name||new Set(a).size!==k||!owner.has(mask(a)))throw Error("key");order.push(owner.get(mask(a)))}
if(new Set(order).size!==orbitCount)throw Error("columns");let col=new Map(order.map((a,i)=>[a,i])),mat=[],seen=new Set;for(let w of d.witnesses){let a=w.subset;if(a.length!==d.d||new Set(a).size!==d.d||a.some(i=>i<0||i>=64))throw Error("subset");let m=mask(a);if(seen.has(m)||boxes.some(x=>(x&m)===m))throw Error("local/duplicate");seen.add(m);
let v=Array(orbitCount).fill(0);for(let i of a){let q=owner.get(m^bit(i));v[col.get(q)]++}mat.push(v);}
let tests=[];for(let p of [1013,1019]){let A=mat.map(x=>Int32Array.from(x)),det=1,rank=0;const inv=x=>{let y=1,n=p-2,b=x;for(;n;n>>=1,b=b*b%p)if(n&1)y=y*b%p;return y};
for(let i=0;i<orbitCount;i++){let j=i;while(j<orbitCount&&!A[j][i])j++;if(j===orbitCount)break;if(j!==i){[A[i],A[j]]=[A[j],A[i]];det=(p-det)%p}let v=A[i][i];det=det*v%p;let z=inv(v);for(let j=i+1;j<orbitCount;j++){let f=A[j][i]*z%p;if(!f)continue;for(let c=i+1;c<orbitCount;c++)A[j][c]=(A[j][c]-f*A[i][c]+p*p)%p;A[j][i]=0}rank++}
if(rank!==orbitCount||!det)throw Error("rank "+d.d);tests.push({p,rank,det})}
let hist={};for(let s of sizes)hist[s]=(hist[s]||0)+1;out.push({d:d.d,orbitCount,covered:owner.size,orbitSizes:hist,rows:mat.length,tests})}return out}
if(typeof module!=="undefined")module.exports={independentRanks};
