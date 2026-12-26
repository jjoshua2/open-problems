function independent(q,coef){
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n},fail=s=>{throw Error(s)},U=1<<18,occ16=[],rank=new Int32Array(65536).fill(-1);
for(let i=0;i<65536;i++)if(pc(i)===8){rank[i]=occ16.length;occ16.push(i)}
const R=occ16.length,holeIndex=new Int32Array(U).fill(-1),groups=[],edges=[];
for(let a=0;a<18;a++)for(let b=a+1;b<18;b++)if(a%3===b%3&&([1,5].includes(Math.floor(b/3)-Math.floor(a/3)))||Math.floor(a/3)===Math.floor(b/3)&&b-a===1){
 const sign=Math.floor(b/3)-Math.floor(a/3)===5?-1:1;let seam=-1;
 if(a%3===b%3&&Math.floor(a/3)===2&&Math.floor(b/3)===3)seam=2*(a%3);
 if(sign===-1)seam=2*(a%3)+1;
 edges.push({a,b,sign,seam});
}
if(edges.length!==30||edges.filter(e=>e.sign<0).length!==3)fail('edges');
for(let a=0;a<18;a++)for(let b=a+1;b<18;b++){const h=(1<<a)|(1<<b),sites=[],pos=new Int8Array(18).fill(-1);for(let j=0;j<18;j++)if(!(h&(1<<j))){pos[j]=sites.length;sites.push(j)}holeIndex[h]=groups.length;groups.push({h,sites,pos})}
const perm=new Map;
function pr(a,b){const key=a*16+b;if(perm.has(key))return perm.get(key);let p=new Int16Array(R);for(let i=0;i<R;i++){let x=occ16[i],bit=x>>a&1,y=(x&((1<<a)-1))|((x>>(a+1))<<a),z=(y&((1<<b)-1))|((y>>b)<<(b+1))|(bit<<b);p[i]=rank[z];if(p[i]<0)fail('permutation')}perm.set(key,p);return p}
for(let g of groups){g.links=[];for(let e of edges){let a=g.pos[e.a],b=g.pos[e.b];if(a>=0&&b>=0){g.links.push({mode:e.seam,ex:(1<<a)|(1<<b)});continue}if(a<0&&b<0)continue;const src=a>=0?e.a:e.b,dst=a>=0?e.b:e.a,ng=holeIndex[g.h^(1<<src)^(1<<dst)],newpos=groups[ng].pos[dst];let n=0;for(let j=Math.min(src,dst)+1;j<Math.max(src,dst);j++)if(g.pos[j]>=0)n++;
g.links.push({mode:e.seam,ng,w:-8*e.sign*(n%2?-1:1),p:pr(g.pos[src],newpos)})
}}
const N=R*groups.length,zero=()=>new Float64Array(N);
if(N!==1969110)fail('dim');
function max(v){let z=0;for(let x of v){if(!Number.isSafeInteger(x))fail('integer');z=Math.max(z,Math.abs(x))}return z}
function apply(v,mode='full',weights=null){let m=max(v);if(m*420*Math.max(1,...(weights||[1]))>=2**53)fail('guard');const w=zero();for(let k=0;k<groups.length;k++){let base=k*R,links=groups[k].links.filter(e=>mode==='full'||mode==='seam'&&e.mode>=0||mode==='internal'&&e.mode<0);
for(let e of links){let fac=weights?weights[e.mode]:1;
if(e.ex!==undefined){let mask=e.ex;for(let i=0;i<R;i++){let z=occ16[i]&mask;if(z!==0&&z!==mask)w[base+i]+=fac*2*(v[base+rank[occ16[i]^mask]]-v[base+i]);}}else {let other=e.ng*R,a=fac*e.w;for(let i=0;i<R;i++)w[base+i]+=a*v[other+e.p[i]];}
}}return w;}
function locate(a,b){let holes=0,z=0,k=0;for(let i=0;i<18;i++){let s=i<9?(a>>(2*i))&3:(b>>(2*(i-9)))&3;if(!s)holes|=1<<i;else{if(s===1)z|=1<<k;k++}}let id=holeIndex[holes]*R+rank[z];if(k!==16||holeIndex[holes]<0||rank[z]<0)fail('seed');return id}
const rd=(x,d)=>{if(!Number.isSafeInteger(x)||!Number.isSafeInteger(d)||d<=0)fail('round');let k=Math.floor(Math.abs(x)/d),r=Math.abs(x)-k*d;if(r<0||r>=d)fail('r');return Math.sign(x)*(k+Number(2*r>=d))},res=v=>{let m=max(v);if(m*1e6>=2**53||m===0)fail('rescale');return v.map(x=>rd(x*1e6,m))},dot=(a,b)=>{let bound=max(a)*max(b);if(!bound)return 0n;if(bound>2**52)fail('product');let n=Math.floor((2**52-1)/bound),s=0n,k=0,t=0;for(let i=0;i<N;i++){t+=a[i]*b[i];if(++k===n){s+=BigInt(t);t=k=0}}return s+BigInt(t)},ratio=(n,d)=>Number((n<0n?-1n:1n)*((2n*(n<0n?-n:n)+d)/(2n*d)));
let p=zero();for(let i=0;i<q.states.length;i++)for(let j=0;j<q.states.length;j++){let z=BigInt(q.v[i])*BigInt(q.v[j]),v=(z<0n?-1n:1n)*((z<0n?-z:z)+500000000000n)/1000000000000n;p[locate(q.states[i],q.states[j])]=Number(v)}
let a=apply(p,'seam',coef.slice(1)),w=res(p.map((x,i)=>rd(coef[0]*x-a[i],coef[0]))),sw=apply(w,'seam'),hw=apply(w,'internal'),fw=apply(w),norm=dot(w,w),num=dot(w,fw);
for(let i=0;i<N;i++)if(sw[i]+hw[i]!==fw[i])fail('split');
let s=ratio(dot(w,sw),norm),h=ratio(dot(w,hw),norm),f=ratio(num,norm),center=(v,x,t)=>res(v.map((q,i)=>q-t*x[i])),v1=center(sw,w,s),v2=center(hw,w,h),v3=center(apply(v1,'seam'),v1,s),f1=center(fw,w,f),f2=center(apply(f1),f1,f),f3=center(apply(f2),f2,f),V=[w,v1,v2,v3,f2,f3],G=[],H=Array.from({length:6},()=>Array(6));
for(let j=0;j<6;j++){let z=apply(V[j]);for(let i=0;i<6;i++)H[i][j]=String(dot(V[i],z));G.push(V.map(x=>String(dot(V[j],x))))}
return {G,H,shifts:{seam:s,internal:h,full:f},norm:String(norm),num:String(num),nonzero:V.map(v=>v.reduce((s,x)=>s+Number(x!==0),0)),max:V.map(max),N,maskCount:groups.length,spinCount:R,edgeCount:edges.length,permutations:perm.size};
}
module.exports=independent;