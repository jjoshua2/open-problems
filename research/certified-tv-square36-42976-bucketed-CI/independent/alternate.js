const bs=Array.from({length:36},(_,i)=>2**i),C=[2,1,-1,-2,-1,1],mod=x=>((x%6)+6)%6,xy=i=>[i%6,i/6|0],idx=(x,y)=>mod(x)+6*mod(y),add=(i,j)=>idx(i%6+j%6,(i/6|0)+(j/6|0)),sub=(i,j)=>idx(i%6-j%6,(i/6|0)-(j/6|0)),F=i=>C[i%6]+C[i/6|0];
const pop=x=>{x>>>=0;x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24};
const has=(m,i)=>i<32?(m>>>i)&1:((Math.floor(m/2**32)>>(i-32))&1);
const below=(m,i)=>i<=32?pop((m>>>0)&(i===32?0xffffffff:(2**i-1))):pop(m>>>0)+pop(Math.floor(m/2**32)&(2**(i-32)-1));
function modes(m){let a=[];for(let i=0;i<36;i++)if(has(m,i))a.push(i);return a}
function diag(a){let k=-a.reduce((s,i)=>s+F(i),0),d=0;for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)d+=4-F(sub(a[i],a[j]));return 36*k+d}
const tab=Array.from({length:36*36},()=>[]);for(let i=0;i<36;i++)for(let j=i+1;j<36;j++)for(let c=0;c<36;c++){let d=sub(add(i,j),c);if(c>=d||c===i&&d===j)continue;let w=F(sub(c,i))-F(sub(c,j));if(w)tab[i*36+j].push([c,d,w,bs[c]+bs[d]])}
function traverse(m,a,fn){for(let x=0;x<13;x++)for(let y=x+1;y<13;y++){let i=a[x],j=a[y],r=m-bs[i]-bs[j],sgn=(x+y-1)&1;for(let [c,d,w,bb] of tab[i*36+j]){if(has(r,c)||has(r,d))continue;let t=r+bb,sign=(sgn+below(r,d)+below(r,c))&1;fn(t,sign?-w:w)}}}
function exact(tr,old){let index=new Map(tr),oldmap=new Map(old),N=0n,H=0n,N0=0n,H0=0n,edges=0,edge0=0,nonzero=0,mom=0,diagSum=0n,offSum=0n,rank=0,checksum=0n;
if(index.size!==tr.length||oldmap.size!==old.length)throw Error("duplicate");
for(let [m,q] of tr){if(!Number.isSafeInteger(m)||m<0||m>=2**36||!Number.isSafeInteger(q))throw Error("integer");let a=modes(m);if(a.length!==13||a.reduce(add,0)!==0)throw Error("sector");rank++;nonzero+=Number(q!==0);let x=BigInt(q),d=BigInt(diag(a)),h=d*x,y=BigInt(oldmap.get(m)||0),h0=d*y;N+=x*x;N0+=y*y;diagSum+=d*x*x;
let seen=new Set();traverse(m,a,(t,w)=>{let v=index.get(t);if(v===undefined)return;if(seen.has(t))throw Error("duplicate row");seen.add(t);edges++;let l=BigInt(w);h+=l*BigInt(v);if(oldmap.has(m)&&oldmap.has(t)){edge0++;h0+=l*BigInt(oldmap.get(t))}checksum+=BigInt(w)*BigInt(m-t)});H+=x*h;H0+=y*h0;offSum+=x*h-d*x*x}
return {rank,nonzero,edges,oldEdges:edge0,mom:0,N:String(N),H:String(H),oldN:String(N0),oldH:String(H0),diag:String(diagSum),offdiag:String(offSum),antisymWeightedChecksum:String(checksum)}}

function bucket(tr,Nstr,Hstr,b,expected){let N=BigInt(Nstr),H=BigInt(Hstr),B=new Map(tr),R=new Map(),events=0,ext=0,mask=2**33,maxPartial=0;
for(let [m,q] of tr){let a=modes(m);if(a.length!==13||a.reduce(add,0)!==0)throw Error("sector");
for(let i=0;i<13;i++)for(let j=i+1;j<13;j++){let p=a[i],s=a[j],r=m-bs[p]-bs[s],pp=(i+j-1)&1;for(let [c,d,w,bb] of tab[p*36+s]){
let t=r+bb;if(Math.floor(t/mask)!==b||has(r,c)||has(r,d))continue;events++;if(B.has(t))continue;ext++;let sign=(pp+below(r,d)+below(r,c))&1,v=(sign?-w:w)*q,acc=(R.get(t)||0)+v;if(!Number.isSafeInteger(v)||!Number.isSafeInteger(acc))throw Error("unsafe");maxPartial=Math.max(maxPartial,Math.abs(acc));R.set(t,acc)}}}
let nz=0,qq=0,sum=0n,ab=0n,qual=[];for(let [m,r] of R){if(!r)continue;nz++;sum+=BigInt(r);ab+=BigInt(Math.abs(r));let dn=BigInt(diag(modes(m)))*N-H;if(dn<36n*N)dn=36n*N;let rr=BigInt(r)**2n;if(10000000n*rr<36n*dn)continue;qq++;qual.push([String(m),r,String(dn)])}
let stat={bucket:b,events,extEvents:ext,structural:R.size,nz,qualified:qq,signed:String(sum),abs:String(ab),maxPartial};for(let key of Object.keys(stat))if(key!=="maxPartial"&&stat[key]!==expected[key])throw Error(key+" mismatch "+stat[key]+" "+expected[key]);return {stat,qual}}
function rank(q,expected){let cmp=(a,b)=>{let x=BigInt(a[1])**2n*BigInt(b[2]),y=BigInt(b[1])**2n*BigInt(a[2]);return x===y?Number(a[0])-Number(b[0]):x>y?-1:1};q.sort(cmp);let sel=q.slice(0,expected.length);if(JSON.stringify(sel)!==JSON.stringify(expected))throw Error("selected ordering mismatch");return {qualified:q.length,selected:sel.length,excluded:q.length-sel.length,last:sel.at(-1),firstExcluded:q[sel.length]}}
