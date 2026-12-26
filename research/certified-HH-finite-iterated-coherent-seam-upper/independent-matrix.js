function matrices(w,yy,shift){
const n=w.n,U=BigInt(w.U),sn=w.n===2?17n:BigInt(w.U===1?17:16),g2=316227766017n**2n,DEN=20000000000000000000000000n,A=(x,m)=>{if(!x)throw Error(m||"assert")};
const M=1<<(2*n),pop=x=>x.toString(2).replace(/0/g,"").length;
const masks=Array.from({length:1<<n},(_,i)=>i).filter(i=>pop(i)===n/2);
function car(s,k,create){let a=Array.from({length:2*n},(_,i)=>i).filter(i=>(s>>i)&1),p=a.filter(i=>i<k).length;if(create===a.includes(k))return null;if(create)a.splice(p,0,k);else a.splice(p,1);return[a.reduce((z,i)=>z+(1<<i),0),p%2?-1n:1n]}
const hop=(s,i,j)=>{let x=car(s,j,false);if(!x)return null;let y=car(x[0],i,true);return y?[y[0],-x[1]*y[1]]:null};
function diag(s){let z=0n;for(let i=0;i<n;i++){let v=BigInt(((s>>i)&1)+((s>>(i+n))&1)),x=20n+sn*(v-1n);z+=DEN*U*(v===2n?1n:0n)+g2*(x*x-40n*v*x)}return z}
const dcache=new Map(),hcache=new Map();function D(s){if(!dcache.has(s))dcache.set(s,diag(s));return dcache.get(s)}function K(s){if(!hcache.has(s)){let a=[];for(let sp=0;sp<2;sp++)for(let i=sp*n;i<sp*n+n-1;i++)for(let [j,k] of [[i,i+1],[i+1,i]]){let t=hop(s,j,k);if(t)a.push(t)}hcache.set(s,a)}return hcache.get(s)}
let basis=[],vcache=new Map(),momcache=new Map();function put(f){for(let [s,v] of f)if(!v)f.delete(s);let id=basis.length;basis.push(f);return id}const add=(m,k,v)=>m.set(k,(m.get(k)||0n)+v);
let f=new Map;for(let s of masks)for(let t of masks)f.set(s+(t<<n),BigInt(w.q[f.size][0]));let q=put(f);
function localCharge(i){let a=basis[i].keys().next().value;if(a===undefined)return null;let p=pop(a&((1<<n)-1)),q=pop(a>>n);for(let s of basis[i].keys())A(pop(s&((1<<n)-1))===p&&pop(s>>n)===q,"charge");return [p,q]}
const charges=new Map;function ch(i){if(!charges.has(i))charges.set(i,localCharge(i));return charges.get(i)}
function op(i,kind,k=0){let key=[i,kind,k].join(",");if(vcache.has(key))return vcache.get(key);let out=new Map;for(let [s,v] of basis[i]){if(kind==="Q"){add(out,s,v*(D(s)*1000n/DEN-shift));for(let [t,sg] of K(s))add(out,t,yy*sg*v)}else{let a=car(s,k,kind==="create");if(a)add(out,a[0],a[1]*v)}}let j=put(out);vcache.set(key,j);return j}
function simp(f){let x=new Map;for(let [c,i,j] of f)if(basis[i].size&&basis[j].size)add(x,i+","+j,c);return [...x].filter(x=>x[1]).map(([k,v])=>[v,...k.split(",").map(Number)])}
function seam(v){let r=[];for(let [c,i,j] of v){let cc=ch(i),sg=(cc[0]+cc[1])%2?-1n:1n;for(let sp=0;sp<2;sp++){r.push([-sg*c,op(i,"create",n-1+sp*n),op(j,"annih",sp*n)]);r.push([sg*c,op(i,"annih",n-1+sp*n),op(j,"create",sp*n)])}}return simp(r)}
function Q(v){return simp(v.flatMap(([c,i,j])=>[[c,op(i,"Q"),j],[c,i,op(j,"Q")]]))}
let P=[[1n,q,q]],T=seam(P),F=[P,T,Q(T),seam(T)],SF=F.map(seam);
for(let v of F)for(let [_,i,j] of v){let a=ch(i),b=ch(j);A(a[0]+b[0]===n&&a[1]+b[1]===n)}
function dot(i,j){let key=i+","+j;if(momcache.has(key))return momcache.get(key);let a=ch(i),b=ch(j),g=0n,v=0n,k=0n;if(a[0]===b[0]&&a[1]===b[1]){for(let [s,x] of basis[j]){let t=basis[i].get(s)||0n;g+=x*t;v+=x*t*D(s);for(let [u,sg] of K(s))k+=x*sg*(basis[i].get(u)||0n)}}let out=[g,v,k];momcache.set(key,out);return out}
function prod(a,b,energy){let g=0n,v=0n,k=0n;for(let [c,i,j] of a)for(let [d,k1,l] of b){let x=dot(i,k1),y=dot(j,l),w=c*d;g+=w*x[0]*y[0];if(energy){v+=w*(x[1]*y[0]+x[0]*y[1]);k+=w*(x[2]*y[0]+x[0]*y[2])}}return[g,v,k]}
let G=[],V=[],H=[];for(let i=0;i<4;i++){G.push([]);V.push([]);H.push([]);for(let j=0;j<4;j++){let [a,b,c]=prod(F[i],F[j],true);G[i].push(String(a));V[i].push(String(b));H[i].push(String(c+prod(F[i],SF[j],false)[0]));}}
return {G,V,K:H,terms:F.map(v=>v.length),vectors:basis.length,cache:momcache.size};
}
