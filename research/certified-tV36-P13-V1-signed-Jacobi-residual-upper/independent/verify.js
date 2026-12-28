function altSetup(){
 const C=[2,1,-1,-2,-1,1],B=2**18,bs=Array.from({length:36},(_,i)=>2**i),mod=x=>(x+12)%6,px=i=>i%6,py=i=>i/6|0,add=(i,j)=>mod(px(i)+px(j))+6*mod(py(i)+py(j)),F=(i,j=0)=>C[mod(px(i)-px(j))]+C[mod(py(i)-py(j))],pc=new Uint8Array(B);
 for(let i=1;i<B;i++)pc[i]=pc[i>>1]+(i&1);
 const has=(m,i)=>i<18?((m%B)&bs[i])!==0:((m/B|0)&bs[i-18])!==0, below=(m,i)=>i<=18?pc[(m%B)&(bs[i]-1)]:pc[m%B]+pc[(m/B|0)&(bs[i-18]-1)];
 let pairs=Array.from({length:36},()=>[]),channels=Array.from({length:1296},()=>[]);
 for(let i=0;i<36;i++)for(let j=i+1;j<36;j++)pairs[add(i,j)].push([i,j]);
 for(let group of pairs)for(let [i,j]of group)for(let [c,d]of group){if(i===c&&j===d)continue;let w=F(c,i)-F(d,i);if(w)channels[i*36+j].push([c,d,w,bs[c]+bs[d]])}
 function modes(m){let a=[];for(let i=0;i<36;i++)if(has(m,i))a.push(i);return a}
 function diag(m,a=modes(m)){let v=0,p=0;for(let i of a)v-=36*F(i);for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)p+=4-F(a[i],a[j]);return v+p}
 function check(a){if(a.length!==13||a.reduce(add,0)!==0)throw Error('sector')}
 function walk(m,a,fn,gate=()=>true){for(let x=0;x<a.length;x++)for(let y=x+1;y<a.length;y++){let i=a[x],j=a[y],r=m-bs[i]-bs[j];for(let [c,d,w,b]of channels[i*36+j]){let t=r+b;if(!gate(t)||has(r,c)||has(r,d))continue;
 // literal CAR annihilate i then j; create d then c
 let sign=below(m,i)+below(m-bs[i],j)+below(r,d)+below(r+bs[d],c);fn(t,sign&1?-w:w)}}}
 return{modes,diag,check,walk}}
function altCensus(s,tr,buckets,N,H,K=16384){
 let S=new Set(tr.map(x=>x[0])),R=new Map,stats=Array.from({length:16},(_,b)=>({b,events:0,ext:0,structural:0,nz:0,signed:0n,abs:0n})),bucket=m=>Math.floor(m/2**32),gate=t=>buckets.includes(bucket(t));
 for(let[m,q]of tr){let a=s.modes(m);s.check(a);s.walk(m,a,(t,w)=>{let v=stats[bucket(t)];v.events++;if(S.has(t))return;v.ext++;let k=(R.get(t)||0)+w*q;if(!Number.isSafeInteger(k))throw Error('safe');R.set(t,k)},gate)}
 let heap=[],worse=(a,b)=>a[2]*b[3]<b[2]*a[3]||a[2]*b[3]===b[2]*a[3]&&a[0]>b[0],cache=new Map;
 function push(x){if(heap.length<K){let i=heap.length;heap.push(x);while(i){let p=(i-1)>>1;if(!worse(heap[i],heap[p]))break;[heap[i],heap[p]]=[heap[p],heap[i]];i=p}}else if(worse(heap[0],x)){heap[0]=x;let i=0;for(;;){let j=2*i+1;if(j>=heap.length)break;if(j+1<heap.length&&worse(heap[j+1],heap[j]))j++;if(!worse(heap[j],heap[i]))break;[heap[i],heap[j]]=[heap[j],heap[i]];i=j}}}
 for(let[m,r]of R){let b=stats[bucket(m)];b.structural++;if(!r)continue;b.nz++;let x=BigInt(r);b.signed+=x;b.abs+=x<0n?-x:x;let d=s.diag(m),dn=cache.get(d);if(!dn){dn=BigInt(d)*N-H;if(dn<36n*N)dn=36n*N;cache.set(d,dn)}push([m,r,x*x,dn])}
 heap.sort((a,b)=>worse(a,b)?1:worse(b,a)?-1:0);return JSON.parse(JSON.stringify({stats:stats.filter(x=>buckets.includes(x.b)),top:heap.map(x=>[x[0],x[1],String(x[3])])},(_,v)=>typeof v==='bigint'?String(v):v))}
function altMom(s,tr,sel,N,H){
 let rows=new Map(tr.map(([m,q])=>[m,[q,0,0]])),round=(a,b)=>{let sign=a<0n?-1n:1n;if(a<0n)a=-a;let q=a/b,r=a%b;return sign*(q+(2n*r>=b?1n:0n))};
 for(let[m,r,d]of sel){if(rows.has(m))throw Error('overlap');let a=Number(round(-BigInt(r),36n)),b=Number(round(-BigInt(r)*N,BigInt(d)));if(!a||!b||!Number.isSafeInteger(a)||!Number.isSafeInteger(b))throw Error('integer response');rows.set(m,[0,a,b])}
 let G=Array.from({length:3},()=>[0n,0n,0n]),A=Array.from({length:3},()=>[0n,0n,0n]),edges=0;for(let[m,v]of rows){let a=s.modes(m);s.check(a);let d=BigInt(s.diag(m,a)),u=v.map(BigInt);for(let i=0;i<3;i++)for(let j=0;j<3;j++){G[i][j]+=u[i]*u[j];A[i][j]+=d*u[i]*u[j]}
 s.walk(m,a,(t,w)=>{let x=rows.get(t);if(!x)return;edges++;if(t<=m)return;let b=x.map(BigInt),W=BigInt(w);for(let i=0;i<3;i++)for(let j=0;j<3;j++)A[i][j]+=W*(u[i]*b[j]+b[i]*u[j])})}
 if(G[0][0]!==N||A[0][0]!==H)throw Error('prior');return JSON.parse(JSON.stringify({G,A,edges,rank:rows.size,response:[...rows].slice(tr.length)},(_,v)=>typeof v==='bigint'?String(v):v))}
