function overlapSetup(){
 const N=16,M=65536,pc=new Uint8Array(M),words=Array.from({length:17},()=>[]),overlap=Array.from({length:13},()=>[]);
 for(let x=0;x<M;x++){if(x)pc[x]=pc[x&(x-1)]+1;words[pc[x]].push(x);if(x<4096)overlap[pc[x]].push(x)}
 function transform(name,w){if(name==="p"){let s=0;for(let i=0;i<16;i++)if(w>>i&1)s+=(i>>2)&1;return[w^65535,s&1?-1:1]}let a=[],y=0,z=0;for(let i=0;i<16;i++)if(w>>i&1){let x=i&3,r=i>>2,k=name==="x"?3-x+4*r:name==="y"?x+4*(3-r):r+4*x;for(let l of a)if(l>k)z++;a.push(k);y|=1<<k}return [y,z&1?-1:1]}
 let actions={};for(let name of ["x","y","s","p"]){let dest=new Uint16Array(M),sg=new Int8Array(M);for(let w=0;w<M;w++){let [y,s]=transform(name,w);dest[w]=y;sg[w]=s}for(let w=0;w<M;w++)if(dest[dest[w]]!==w||sg[w]*sg[dest[w]]!==1)throw Error("involution "+name);actions[name]={dest,sg}}
 function block(n,chars){let generators=Object.entries(chars).map(([g,s])=>{if(!actions[g]||Math.abs(s)!==1)throw Error("character "+g);return[actions[g],s]}),seen=new Uint8Array(M),ix=new Int32Array(M).fill(-1),sg=new Int8Array(M),rep=[],sizes=[];for(let x of words[n]){if(seen[x])continue;let orbit=[x],p=new Map([[x,1]]),bad=false;for(let k=0;k<orbit.length;k++){let t=orbit[k];for(let [g,s]of generators){let y=g.dest[t],v=p.get(t)*g.sg[t]*s;if(pc[y]!==n)throw Error("rank character");if(p.has(y)){if(p.get(y)!==v)bad=true}else{p.set(y,v);orbit.push(y)}}}for(let y of orbit)seen[y]=1;if(bad)continue;let j=rep.length;rep.push(x);sizes.push(orbit.length);for(let [y,v]of p){ix[y]=j;sg[y]=v}}return{n,chars,rep,sizes,ix,sg}}
 function expand(w){let b=block(w.n,w.chars);if(JSON.stringify(b.rep)!==JSON.stringify(w.rep)||JSON.stringify(b.sizes)!==JSON.stringify(w.sizes))throw Error("witness rep/sizes "+w.i);if(w.cut!==-6118912||w.scale!==262144)throw Error("witness cut/scale");if(!Array.isArray(w.vec))throw Error("vec");let v=w.vec;
 // vec must be list of columns in unnormalized orbit basis.
 let out=[];for(let j=0;j<v.length;j++){let c=v[j];if(c.length!==b.rep.length)throw Error("column length "+w.i);let q=new Float64Array(M);for(let x of words[w.n])if(b.ix[x]>=0){let a=Number(c[b.ix[x]]);if(!Number.isSafeInteger(a))throw Error("unsafe vector");q[x]=a*b.sg[x]}out.push({n:w.n,chars:w.chars,i:w.i,col:j,q})}
 return out}
 function copy(v,name){let g=actions[name],q=new Float64Array(M),n=name==="p"?16-v.n:v.n;for(let x of words[v.n])q[g.dest[x]]=v.q[x]*g.sg[x];let chars=name==="p"?{...v.chars,PH:true}:{...v.chars,x:v.chars.y,y:v.chars.x,swap:true};return{...v,n,chars,q}}
 function all(wits){let orig=wits.flatMap(expand),v=[];for(let a of orig){v.push(a);if(a.chars.x===-1&&a.chars.y===1)v.push(copy(a,"s"))}for(let a of [...v])if(a.n<8)v.push(copy(a,"p"));return v}
 return{pc,words,overlap,actions,block,expand,all}
}
const RSC=2**18, R2=BigInt(RSC)**2n;
function exactLocalPSD(b,cut,vec,reserve=1){
 let n=b.rep.length,g=b.sizes,gv=vec.map(q=>q.map((z,i)=>z*g[i]));if(vec.some(q=>q.length!==n))throw Error('size');
 let A=Array.from({length:n},()=>new Float64Array(n)),D=BigInt(cut),gn=gv.map(q=>q.map(BigInt)),gs=g.map(BigInt);
 for(let i=0;i<n;i++){for(let [j,v]of b.R[i])if(j<=i)A[i][j]=v*g[i];A[i][i]-=cut*g[i]+reserve;for(let j=0;j<=i;j++){let z=0;for(let h=0;h<gv.length;h++)z+=gv[h][i]*gv[h][j];A[i][j]+=z/Number(R2)}}
 // In-place ordinary Cholesky; proposal only.
 for(let i=0;i<n;i++){let a=A[i];for(let j=0;j<=i;j++){let c=A[j],v=a[j];for(let k=0;k<j;k++)v-=a[k]*c[k];if(i===j){if(v<=0)return {pass:false,reason:'proposal not PD',row:i,pivot:v,n};a[j]=Math.sqrt(v)}else a[j]=v/c[j]}}
 const F=2**19,FS=BigInt(F)**2n,base=2**16,BB=BigInt(base),hi=Array.from({length:n},()=>new Int32Array(n)),lo=Array.from({length:n},()=>new Int32Array(n));let H=0,Q=0;
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let z=Math.round(F*A[i][j]);if(!Number.isSafeInteger(z))throw Error('factor integer');let u=Math.floor(z/base),v=z-u*base;hi[i][j]=u;lo[i][j]=v;H=Math.max(H,Math.abs(u));Q=Math.max(Q,v)}
 if(n*H*H>=2**52||2*n*H*Q>=2**52||n*Q*Q>=2**52)return {pass:false,reason:'limb guard',maxH:H,maxL:Q,n};
 let diag=Array(n).fill(0n),off=Array(n).fill(0n),abs=x=>x<0n?-x:x,entries=0;
 for(let i=0;i<n;i++){let hiI=hi[i],loI=lo[i],ri=b.R[i];for(let j=0;j<=i;j++){let hiJ=hi[j],loJ=lo[j],hh=0,hl=0,ll=0;for(let k=0;k<=j;k++){hh+=hiI[k]*hiJ[k];hl+=hiI[k]*loJ[k]+loI[k]*hiJ[k];ll+=loI[k]*loJ[k]}if(![hh,hl,ll].every(Number.isSafeInteger))throw Error('dot');
 let target=(BigInt(ri.get(j)??0)*gs[i]-(i===j?D*gs[i]:0n))*R2;for(let q of gn)target+=q[i]*q[j];let v=target*FS-R2*(BigInt(hh)*BB*BB+BigInt(hl)*BB+BigInt(ll));if(i===j)diag[i]=v;else{off[i]+=abs(v);off[j]+=abs(v)}entries++}}
 let min=diag[0]-off[0];for(let i=1;i<n;i++)if(diag[i]-off[i]<min)min=diag[i]-off[i];return {pass:min>0n,n,entries,maxH:H,maxL:Q,marginNum:String(min),marginDen:String(R2*FS),marginApprox:Number(min)/Number(R2*FS)}
}

function physicalRows(s,w){const pc=s.pc,terms=w.coeff.map(([kind,h,z,c])=>({kind,c,h,zmask:z.reduce((m,i)=>m|(1<<i),0)})),H=new Map;for(let x of s.words[8]){let row=new Map;for(let t of terms){let y=x,v=t.c*(pc[x&t.zmask]&1?-1:1);if(t.kind==="K"){let [a,b]=t.h;if(Boolean(x&(1<<a))===Boolean(x&(1<<b)))continue;let src=x&(1<<a)?a:b,dst=src===a?b:a,sign1=pc[x&((1<<src)-1)]%2?-1:1,m=x^(1<<src),sign2=pc[m&((1<<dst)-1)]%2?-1:1;y=m|(1<<dst);v*=-sign1*sign2}row.set(y,(row.get(y)||0)+v)}for(let [y,v]of row)if(!v)row.delete(y);H.set(x,row)}let nnz=0,sym=0;for(let [x,row]of H)for(let [y,v]of row){nnz++;if(H.get(y).get(x)!==v)throw Error("Hermitian CAR");for(let [name,g]of Object.entries(s.actions)){let z=g.dest[x],q=g.dest[y],b=H.get(z);if(b.get(q)!==v*g.sg[x]*g.sg[y])throw Error("signed symmetry "+name);sym++}}return {H,nnz,sym}}
function literalBlock(s,pr,n,chars){let b=s.block(n,chars),R=[];for(let i=0;i<b.rep.length;i++){let x=b.rep[i],row=new Map;for(let[y,v]of pr.H.get(x)){let j=b.ix[y];if(j>=0)row.set(j,(row.get(j)||0)+v*b.sg[y])}for(let [j,z]of row)if(!z)row.delete(j);R.push(row)}let weighted=0;for(let i=0;i<R.length;i++)for(let[j,z]of R[i]){if(z*b.sizes[i]!==((R[j].get(i)||0)*b.sizes[j]))throw Error("literal weighted symmetry");weighted++}return{...b,R,weighted}}
function auditV4(s,pr,x){let b=literalBlock(s,pr,x.n,x.chars);if(JSON.stringify(b.rep)!==JSON.stringify(x.rep)||JSON.stringify(b.sizes)!==JSON.stringify(x.sizes)||x.cut!==-9949311||x.scale!==262144)throw Error("witness geometry");let p=exactLocalPSD(b,x.cut,x.vec,100);return {i:x.i,p,method:"literal creation/annihilation CAR, exact two-limb dot F2^19 reserve100",dim:b.rep.length,rank:x.vec.length,weighted:b.weighted,physicalRows:pr.H.size,physicalNnz:pr.nnz,physicalSymmetryChecks:pr.sym}}

if(typeof require!=="undefined"&&require.main===module){let fs=require("node:fs"),path=require("node:path"),root=process.argv[2]||".",read=p=>JSON.parse(fs.readFileSync(path.join(root,p),"utf8")),w=read("gauge.json"),s=overlapSetup(),pr=physicalRows(s,w);console.log(JSON.stringify([15,16,17,18,21,22,23,24].map(i=>auditV4(s,pr,read("local/"+i+".json")))))}
