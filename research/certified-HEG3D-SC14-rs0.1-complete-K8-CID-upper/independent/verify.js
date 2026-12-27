function model(cut){
const orb=[];for(let x=-2;x<=2;x++)for(let y=-2;y<=2;y++)for(let z=-2;z<=2;z++)if(x*x+y*y+z*z<=cut)orb.push([x,y,z]);orb.sort((a,b)=>a.reduce((s,x)=>s+x*x,0)-b.reduce((s,x)=>s+x*x,0));
const O=orb.length,n=2*O,D=144403552893600n,bits=Array.from({length:n},(_,i)=>1n<<BigInt(i)),prefix=bits.map(x=>x-1n),ix=new Map(orb.map((a,i)=>[a.join(","),i])),lookup=new Map(bits.map((b,i)=>[b,i])),spin=i=>(i>=O?1:0),p=i=>orb[i%O],K=Array.from({length:n},(_,i)=>p(i).reduce((s,x)=>s+x*x,0)),HF=bits.reduce((v,b,i)=>K[i]<=1?v|b:v,0n);
const occ=x=>{let a=[];while(x){let z=x&-x;a.push(lookup.get(z));x^=z}return a},par=x=>{let r=0;while(x){r^=1;x&=x-1n}return r},dist=(i,j)=>p(i).reduce((s,x,t)=>s+(x-p(j)[t])**2,0);
function transfer(i,j,a,b){let x=0n,y=0n;if(spin(i)===spin(a)&&spin(j)===spin(b)){let r=dist(i,a);if(!r||D%BigInt(r))throw Error("direct");x=D/BigInt(r)}if(spin(i)===spin(b)&&spin(j)===spin(a)){let r=dist(i,b);if(!r||D%BigInt(r))throw Error("exchange");y=D/BigInt(r)}return x-y}
function car(x,seq){let sign=1n;for(let [i,c]of seq){if(Boolean(x&bits[i])===c)throw Error("invalid CAR");if(par(x&prefix[i]))sign=-sign;x^=bits[i]}return [x,sign]}
function neigh(x,cb){let a=occ(x);for(let i0=0;i0<a.length;i0++)for(let j0=i0+1;j0<a.length;j0++){let i=a[i0],j=a[j0];for(let q=spin(i)*O;q<(spin(i)+1)*O;q++){if(x&bits[q])continue;let m=p(i).map((z,l)=>z+p(j)[l]-p(q)[l]);let b0=ix.get(m.join(","));if(b0===undefined)continue;let r=b0+spin(j)*O;if(q===r||x&bits[r]||spin(i)===spin(j)&&q>r)continue;let [u,v]=q<r?[q,r]:[r,q],z=transfer(i,j,u,v);if(!z)continue;let[y,s]=car(x,[[i,false],[j,false],[v,true],[u,true]]);cb(y,s*z)}}}
function diag(x){let a=occ(x),k=0,v=0n;for(let i=0;i<a.length;i++){k+=K[a[i]];for(let j=0;j<i;j++)if(spin(a[i])===spin(a[j]))v-=D/BigInt(dist(a[i],a[j]))}return[k,v]}
const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]],G=[],ho=occ(HF),inv=(a,b)=>a>b?1:0;
function literal(x,g){let a=occ(x).map(i=>g[i]),y=0n,e=0;for(let i=0;i<a.length;i++){y|=bits[a[i]];for(let j=0;j<i;j++)e^=inv(a[j],a[i])}return[y,e]}
for(let perm of perms)for(let s=0;s<8;s++)for(let f=0;f<2;f++){let g=Array.from({length:n},(_,i)=>ix.get(perm.map((j,t)=>p(i)[j]*(s>>t&1?-1:1)).join(","))+(spin(i)^f)*O);let[y,e]=literal(HF,g);if(y!==HF)throw Error("HF symmetry");let incident=Uint8Array.from({length:n},(_,i)=>ho.reduce((s,j)=>i===j?s:s^inv(g[Math.min(i,j)],g[Math.max(i,j)]),0)),B=g.map(i=>bits[i]);G.push({g,e,incident,B})}
function image(x){let o=new Map,nullity=false;for(let {g,e}of G){let[y,s]=literal(x,g),z=s^e;if(o.has(y)&&o.get(y)!==z)nullity=true;else o.set(y,z)}return {o,nullity}}
function sector(x){let o=occ(x);if(o.length!==14||o.filter(i=>!spin(i)).length!==7||[0,1,2].some(j=>o.reduce((s,i)=>s+p(i)[j],0)!==0))throw Error("bad sector")}
return {orb,O,n,D,bits,HF,K,occ,neigh,diag,car,transfer,image,G,literal,sector,lookup,spin,p,ix}
}
function check(row,prior){
let m=model(row.cut),xs=row.states.map(BigInt),q=row.q.map(BigInt),idx=new Map(xs.map((x,i)=>[x,i])),HF=m.HF,D=m.D;
if(JSON.stringify(row.orb)!==JSON.stringify(m.orb)||xs[0]!==HF||idx.size!==xs.length||q.length!==xs.length)throw Error("source support");
let expected=new Set([HF]);m.neigh(HF,(y,z)=>{if(!z||expected.has(y))throw Error("HF duplicate");expected.add(y)});if(expected.size!==idx.size||xs.some(x=>!expected.has(x)))throw Error("incomplete HF-connected doubles");if(prior&&(JSON.stringify(row.states)!==JSON.stringify(prior.states)||JSON.stringify(row.q)!==JSON.stringify(prior.optimized.q)))throw Error("heldout no-refit");
let groups=[],which=[],phase=[],seen=new Set,kin=[],N=0n,Kn=0n,X=0n,edges=0,positive=0,negative=0,zero=0,repVisits=0,checks=0;
for(let i=0;i<xs.length;i++){let x=xs[i];m.sector(x);if(!q[i])throw Error("zero q");if(seen.has(x))continue;let o=m.image(x),r=[...o.o.keys()].reduce((a,b)=>a<b?a:b),t=m.image(r);if(o.nullity||t.nullity)throw Error("null");let j=groups.length;groups.push({rep:String(r),size:t.o.size});for(let[y,e]of t.o){let a=idx.get(y);if(a===undefined||q[a]!==q[idx.get(r)]*(e?-1n:1n))throw Error("signed symmetry");seen.add(y);which[a]=j;phase[a]=e?-1n:1n;checks++}}
if(JSON.stringify(groups)!==JSON.stringify(row.groups))throw Error("groups");
let A=Array.from({length:groups.length},()=>Array(groups.length).fill(0n));for(let i=0;i<xs.length;i++){let x=xs[i],[k,v]=m.diag(x),sq=q[i]*q[i];N+=sq;Kn+=BigInt(k)*sq;X+=sq*v;let w=which[i];if(String(x)===groups[w].rep){kin[w]=String(k);A[w][w]+=v}
for(let j=0;j<i;j++){let y=xs[j],h=x&~y,b=h&-h,r=h^b,s=r&-r;if(!b||!s||r!==s)continue;let [p1,p2]=[m.lookup.get(b),m.lookup.get(s)],l=m.occ(y&~x);if(l.length!==2)throw Error("xor");let[a,b2]=l,z=m.transfer(p1,p2,a,b2);if(!z){zero++;continue}let[target,sg]=m.car(x,[[p1,false],[p2,false],[b2,true],[a,true]]);if(target!==y)throw Error("CAR");z*=sg;X+=2n*q[i]*q[j]*z;edges++;if(z>0n)positive++;else negative++;
if(String(x)===groups[which[i]].rep){A[which[i]][which[j]]+=phase[j]*z;repVisits++}if(String(y)===groups[which[j]].rep){A[which[j]][which[i]]+=phase[i]*z;repVisits++}
}}
const mat=A.map(r=>r.map(String));if(JSON.stringify(mat)!==JSON.stringify(row.A)||JSON.stringify(kin.map(Number))!==JSON.stringify(row.K.map(Number))||repVisits!==row.links)throw Error("orbit matrix");for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)if(BigInt(groups[i].size)*A[i][j]!==BigInt(groups[j].size)*A[j][i])throw Error("weighted transpose");
const floor=(a,b)=>a/b-(a<0n&&a%b?1n:0n),ceil=(a,b)=>-floor(-a,b),lo=130773167904650n*Kn*D+(X>=0n?819303063920n:819303063925n)*X-51120767329625n*N*D,hi=130773167904674n*Kn*D+(X>=0n?819303063925n:819303063920n)*X-51120767311606n*N*D;let o={N:String(N),Kn:String(Kn),X:String(X),interval12:[String(floor(lo,N*D)),String(ceil(hi,N*D))]};for(let k of Object.keys(o))if(JSON.stringify(o[k])!==JSON.stringify(row[k]))throw Error(k);
return {cut:row.cut,orbitals:m.O,states:xs.length,groups:groups.length,edges,positive,negative,zero,repVisits,signedSupportChecks:checks,...o,matrix:mat};
}
const fs=require('node:fs'),read=i=>JSON.parse(fs.readFileSync(process.argv[i]));console.log(JSON.stringify({heldout:check(read(2),read(4)),primary:check(read(3))},null,2));
