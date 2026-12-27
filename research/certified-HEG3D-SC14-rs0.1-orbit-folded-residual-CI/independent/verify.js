function model(cut){
const orb=[];for(let x=-2;x<=2;x++)for(let y=-2;y<=2;y++)for(let z=-2;z<=2;z++)if(x*x+y*y+z*z<=cut)orb.push([x,y,z]);orb.sort((a,b)=>a.reduce((s,x)=>s+x*x,0)-b.reduce((s,x)=>s+x*x,0));
const O=orb.length,n=2*O,D=5354228880n,bits=Array.from({length:n},(_,i)=>1n<<BigInt(i)),prefix=bits.map(x=>x-1n),ix=new Map(orb.map((a,i)=>[a.join(","),i])),lookup=new Map(bits.map((b,i)=>[b,i])),spin=i=>(i>=O?1:0),p=i=>orb[i%O],K=Array.from({length:n},(_,i)=>p(i).reduce((s,x)=>s+x*x,0)),HF=bits.reduce((v,b,i)=>K[i]<=1?v|b:v,0n);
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
function foldIndependent(row,expected,heldout){
let m=model(row.cut),{HF,G}=m;if(JSON.stringify(row.orb)!==JSON.stringify(m.orb))throw Error("orb");let xs=row.states.map(BigInt),q=row.optimized.q.map(BigInt),base=new Map(xs.map((x,i)=>[x,q[i]])),seen=new Set,cache=new Map,acc=new Map,nulls=new Set,links=0,weighted=0,parents=0,canon=0,clears=0,phaseChecks=0;
function canonical(x){let c=cache.get(x);if(c)return c;canon++;let toggle=m.occ(x^HF),o=new Map,bad=false,rep=null;
 // Independent quadratic parity difference over toggled indices: f_g(HF xor delta)+f_g(HF).
 for(let {g,B,incident}of G){let e=0,y=HF;for(let i=0;i<toggle.length;i++){let a=toggle[i];e^=incident[a];y^=B[a];for(let j=0;j<i;j++)e^=+(g[toggle[j]]>g[a])}if(o.has(y)&&o.get(y)!==e)bad=true;else o.set(y,e);if(rep===null||y<rep)rep=y}
 if(heldout){let t=m.image(x);if(t.nullity!==bad||t.o.size!==o.size||(!bad&&[...o].some(([y,e])=>t.o.get(y)!==e)))throw Error("literal phase");phaseChecks++}
 let repPhase=o.get(rep);if(cache.size+o.size>250000){cache.clear();clears++}
 for(let [y,e]of o)cache.set(y,{rep,e:e^repPhase,size:o.size,bad});return cache.get(x)
}
for(let x of xs){if(seen.has(x))continue;let t=m.image(x);if(t.nullity)throw Error("parent null");let rep=[...t.o.keys()].reduce((a,b)=>a<b?a:b),op=m.image(rep);for(let[y,e]of op.o){if(base.get(y)!==(e?-base.get(rep):base.get(rep)))throw Error("parent covariance");seen.add(y)}parents++;
 m.neigh(rep,(y,z)=>{if(base.has(y))return;let r=m.occ(y&~HF).length;if(r!==3&&r!==4)return;links++;weighted+=op.o.size;let t=canonical(y);if(t.bad){nulls.add(t.rep);return}let o=acc.get(t.rep)||{z:0n,size:t.size,r};if(o.size!==t.size||o.r!==r)throw Error("size or rank");o.z+=BigInt(op.o.size)*base.get(rep)*z*(t.e?-1n:1n);acc.set(t.rep,o)})
}
let nonzero=0,zero=0,norm=0n,rows=[],selected=[],ors=[],skips=0;for(let[x,o]of acc){if(o.z%BigInt(o.size))throw Error("fold divisibility");let z=o.z/BigInt(o.size);if(!z){zero+=o.size;continue}let d=m.diag(x)[0]-12;if(d<=0)throw Error("nonpositive kinetic score");rows.push({x,z,d,size:o.size,rank:o.r});norm+=z*z*BigInt(o.size);nonzero+=o.size}
rows.sort((a,b)=>{let c=a.z*a.z*BigInt(b.d)-b.z*b.z*BigInt(a.d);return c>0n?-1:c<0n?1:a.x<b.x?-1:a.x>b.x?1:0});
for(let t of rows){if(selected.length+t.size>1200){skips++;continue}let o=m.image(t.x);if(o.nullity||o.o.size!==t.size)throw Error("orbit confirmation");ors.push({rep:String(t.x),z:String(t.z),d:t.d,size:t.size,rank:t.rank});for(let[y,e]of o.o)selected.push({x:String(y),z:String(e?-t.z:t.z),d:t.d,rank:t.rank});if(selected.length===1200)break}
let literal=null;if(heldout){let raw=new Map;for(let[x,a]of base)m.neigh(x,(y,z)=>{if(base.has(y))return;let r=m.occ(y&~HF).length;if(r!==3&&r!==4)return;raw.set(y,(raw.get(y)||0n)+a*z)});let n=0,bad=0;for(let[x,z]of raw){let c=canonical(x);if(c.bad){bad++;if(z)throw Error("null cancellation")}else{let o=acc.get(c.rep);if(!o||z!==(c.e?-o.z:o.z)/BigInt(o.size))throw Error("literal fold residual");if(z)n++}}if(n!==nonzero)throw Error("raw census");literal={targets:raw.size,nonzero:n,nulls:bad,validZero:zero};}
let out={parents,links,fullLinks:weighted,orbits:acc.size,zeroOrbits:nulls.size,count:nonzero,zero,skips,norm:String(norm),literal,canon,clears,phaseChecks,ors,selected};for(let k of ["parents","links","fullLinks","orbits","zeroOrbits","count","zero","skips","norm"])if(out[k]!==expected[k])throw Error(k+" "+out[k]+" vs "+expected[k]);if(JSON.stringify(ors)!==JSON.stringify(expected.ors))throw Error("selected ordered orbit score");
let lookup=new Map(expected.selected.map(x=>[x.x,x]));if(lookup.size!==selected.length||selected.some(x=>JSON.stringify(x)!==JSON.stringify(lookup.get(x.x))))throw Error("selected signed masks");
if(heldout)for(let k of ["targets","nonzero","nulls","validZero"])if(literal[k]!==expected.fullLiteral[k])throw Error("literal "+k);
return out
}
function jointIndependent(cut,row,prior,selection){
const m=model(cut),xs=row.states.map(BigInt),q=Object.keys(row.outputs).filter(k=>k!=="literal").map(k=>row.outputs[k].q.map(BigInt)),names=Object.keys(row.outputs).filter(k=>k!=="literal"),idx=new Map(xs.map((x,i)=>[x,i])),D=m.D;
if(idx.size!==xs.length||xs.length!==prior.states.length+1200||JSON.stringify(row.states.slice(0,prior.states.length))!==JSON.stringify(prior.states))throw Error("support");if(row.states.slice(prior.states.length).some((x,i)=>x!==selection.selected[i].x))throw Error("selection ordering");if(q[0].some((v,i)=>v!==(i<prior.states.length?BigInt(prior.optimized.q[i]):0n)))throw Error("parent coeff");if(q[1].some((v,i)=>v!==q[2][i])||selection.selected.some(x=>x.d!==4))throw Error("score degeneracy");
let which=[],phase=[],size=[],reps=[],seen=new Set,kk=[],N=q.map(()=>0n),K=q.map(()=>0n),X=q.map(()=>0n),A=[],edges=0,zero=0,symChecks=0;for(let i=0;i<xs.length;i++){let x=xs[i];m.sector(x);if(seen.has(x))continue;let o=m.image(x),r=[...o.o.keys()].reduce((a,b)=>a<b?a:b),t=m.image(r),j=reps.length;reps.push(String(r));size.push(t.o.size);if(o.nullity||t.nullity)throw Error("support null");
 let ri=idx.get(r);for(let[y,e]of t.o){let u=idx.get(y);if(u===undefined)throw Error("closure");seen.add(y);phase[u]=e?-1n:1n;which[u]=j;for(let c of q)if(c[u]!==phase[u]*c[ri])throw Error("frozen covariance");symChecks+=4}
}
if(JSON.stringify(reps.map((rep,i)=>({rep,size:size[i]})))!==JSON.stringify(row.groups))throw Error("groups");
A=Array.from({length:reps.length},()=>Array(reps.length).fill(0n));let repvisits=0;for(let i=0;i<xs.length;i++){let x=xs[i],[k,v]=m.diag(x);for(let a=0;a<q.length;a++){let z=q[a][i]*q[a][i];N[a]+=z;K[a]+=z*BigInt(k);X[a]+=z*v}
 let w=which[i];if(String(x)===reps[w]){kk[w]=String(k);A[w][w]+=v}
 for(let j=0;j<i;j++){let y=xs[j],h=x&~y,b=h&-h,r=h^b,s=r&-r;if(!b||!s||r!==s)continue;let [p1,p2]=[m.lookup.get(b),m.lookup.get(s)],l=m.occ(y&~x);if(l.length!==2)throw Error("xor");let [a,b2]=l;let z=m.transfer(p1,p2,a,b2);if(!z){zero++;continue}let [target,sg]=m.car(x,[[p1,false],[p2,false],[b2,true],[a,true]]);if(target!==y)throw Error("CAR");z*=sg;edges++;for(let c=0;c<q.length;c++)X[c]+=2n*q[c][i]*q[c][j]*z;
 if(String(x)===reps[which[i]]){A[which[i]][which[j]]+=phase[j]*z;repvisits++}
 if(String(y)===reps[which[j]]){A[which[j]][which[i]]+=phase[i]*z;repvisits++}
 }
}
let mat=A.map(r=>r.map(String));if(JSON.stringify(mat)!==JSON.stringify(row.matrix)||JSON.stringify(kk)!==JSON.stringify(row.kin)||repvisits!==row.links)throw Error("orbit matrix");for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)if(BigInt(size[i])*A[i][j]!==BigInt(size[j])*A[j][i])throw Error("weighted transpose");
const floor=(a,b)=>a/b-(a<0n&&a%b?1n:0n),ceil=(a,b)=>-floor(-a,b);let outputs={};for(let i=0;i<q.length;i++){let n=N[i],k=K[i],v=X[i],lo=130773167904650n*k*D+(v>=0n?819303063920n:819303063925n)*v-51120767329625n*n*D,hi=130773167904674n*k*D+(v>=0n?819303063925n:819303063920n)*v-51120767311606n*n*D;let x={N:String(n),K:String(k),X:String(v),interval12:[String(floor(lo,n*D)),String(ceil(hi,n*D))]};for(let key of Object.keys(x))if(JSON.stringify(x[key])!==JSON.stringify(row.outputs[names[i]][key]))throw Error(names[i]+" "+key);outputs[names[i]]=x}
if(edges!==row.outputs.literal.edges)throw Error("edges");return {support:xs.length,orbits:reps.length,edges,zero,symChecks,repvisits,matrix:mat,outputs}
}
const fs=require('node:fs'),read=i=>JSON.parse(fs.readFileSync(process.argv[i]));let h=read(2).find(x=>x.cut===2),p=read(3),hs=read(4),ps=read(5),hj=read(6),pj=read(7);console.log(JSON.stringify({heldout:{fold:foldIndependent(h,hs,true),joint:jointIndependent(2,hj,h,hs)},primary:{fold:foldIndependent(p,ps,false),joint:jointIndependent(6,pj,p,ps)}},null,2));
