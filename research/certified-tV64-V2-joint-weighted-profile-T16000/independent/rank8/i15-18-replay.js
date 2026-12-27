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
function stateKey(v){return JSON.stringify([v.i,v.col,v.n,v.chars])}
function jointGram(s,states,n,previous=null){
 const B=65536,BB=65536n,cols=[];for(let t=0;t<16;t++)for(let i=0;i<states.length;i++)if(states[i].n===n-s.pc[t])cols.push({t,i,a:states[i]});let k=cols.length,M=2*k;
 let prepared=states.map(a=>{let hi=new Float64Array(65536),lo=new Float64Array(65536),mh=0,ml=0;for(let x of s.words[a.n]){let v=a.q[x],h=Math.floor(v/B),l=v-h*B;if(!Number.isSafeInteger(v)||l<0||l>=B)throw Error("limb prep");hi[x]=h;lo[x]=l;mh=Math.max(mh,Math.abs(h));ml=Math.max(ml,l)}return{hi,lo,mh,ml}});
 function dot(i,j,positions,ia,ib){let a=prepared[i],b=prepared[j],len=positions.length;if(len===0)return 0n;let kcap=Math.floor((2**51-1)/Math.max(1,a.mh*b.mh,a.mh*b.ml+a.ml*b.mh,a.ml*b.ml));if(kcap<1)throw Error("one limb term exceeds guard");let h=0n,m=0n,l=0n;
 for(let start=0;start<len;start+=kcap){let stop=Math.min(len,start+kcap),hh=0,hl=0,ll=0;for(let x=start;x<stop;x++){let p=positions[x],u=ia(p),v=ib(p);hh+=a.hi[u]*b.hi[v];hl+=a.hi[u]*b.lo[v]+a.lo[u]*b.hi[v];ll+=a.lo[u]*b.lo[v]}if(![hh,hl,ll].every(Number.isSafeInteger))throw Error("dot safe");h+=BigInt(hh);m+=BigInt(hl);l+=BigInt(ll)}return h*BB*BB+m*BB+l}
 let G=Array.from({length:M},()=>Array(M).fill(0n)),same=0,cross=0,nonzero=0,prevIndex=previous?new Map(previous.cols.map((z,i)=>[z.t+':'+z.key,i])):null,oi=cols.map(z=>prevIndex?.get(z.t+':'+stateKey(z.a))),reused=0;
 // same side disjoint external t; both left/right norms same exact.
 for(let i=0;i<k;i++)for(let j=0;j<=i;j++){let a=cols[i],b=cols[j];if(a.t!==b.t)continue;let z;if(previous&&oi[i]!==undefined&&oi[j]!==undefined){z=BigInt(previous.G[oi[i]][oi[j]]);reused++}else z=dot(a.i,b.i,s.words[a.a.n],x=>x,x=>x);G[i][j]=G[j][i]=G[k+i][k+j]=G[k+j][k+i]=z;same++;if(z)nonzero++}
 // C0 left16 sites + fixed rightmost4; C1 right16 sites+fixed leftmost4, common 12 central sites.
 for(let i=0;i<k;i++)for(let j=0;j<k;j++){let a=cols[i],b=cols[j],nr=n-s.pc[a.t]-s.pc[b.t];if(nr<0||nr>12)continue;let z;if(previous&&oi[i]!==undefined&&oi[j]!==undefined){z=BigInt(previous.G[oi[i]][previous.k+oi[j]]);reused++}else z=dot(a.i,b.i,s.overlap[nr],m=>b.t+(m<<4),m=>m+(a.t<<12));G[i][k+j]=G[k+j][i]=z;cross++;if(z)nonzero++}
 return{n,k,M,cols:cols.map(c=>({t:c.t,i:c.i,key:stateKey(c.a)})),G,same,cross,nonzero,reused}
}
function jointPSD(g,lambda,eps=.01){
 const n=g.M,S=2n**36n,Q=2**28,BB=65536,B=BigInt(BB),QQ=BigInt(Q)**2n,abs=x=>x<0n?-x:x,ck=(x,m)=>{if(!x)throw Error(m)};
 if(!n)return{n:g.n,lambda,pass:true,empty:true};let L=Array.from({length:n},()=>new Float64Array(n));
 const entry=(i,j)=>(i===j?BigInt(lambda)*S:0n)-g.G[i][j];
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let z=Number(entry(i,j))/Number(S)-(i===j?eps:0);for(let l=0;l<j;l++)z-=L[i][l]*L[j][l];if(i===j){if(!(z>0))return{n:g.n,lambda,pass:false,failure:"proposal nonpositive",index:i,z};L[i][j]=Math.sqrt(z)}else L[i][j]=z/L[j][j]}
 let hi=Array.from({length:n},()=>new Float64Array(n)),lo=Array.from({length:n},()=>new Float64Array(n)),mh=0,ml=0;for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let z=Math.round(Q*L[i][j]),h=Math.floor(z/BB),l=z-h*BB;ck(Number.isSafeInteger(z),"factor safe");hi[i][j]=h;lo[i][j]=l;mh=Math.max(mh,Math.abs(h));ml=Math.max(ml,l)}
 let cap=Math.floor((2**51-1)/Math.max(1,mh*mh,2*mh*ml,ml*ml));ck(cap>=1,"factor limb guard");let d=Array(n).fill(0n),rad=Array(n).fill(0n);
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let h=0n,m=0n,l=0n;for(let start=0;start<=j;start+=cap){let stop=Math.min(j+1,start+cap),hh=0,hl=0,ll=0;for(let z=start;z<stop;z++){hh+=hi[i][z]*hi[j][z];hl+=hi[i][z]*lo[j][z]+lo[i][z]*hi[j][z];ll+=lo[i][z]*lo[j][z]}ck([hh,hl,ll].every(Number.isSafeInteger),"factor accumulation");h+=BigInt(hh);m+=BigInt(hl);l+=BigInt(ll)}let z=entry(i,j)*QQ-S*(h*B*B+m*B+l);if(i===j)d[i]=z;else{rad[i]+=abs(z);rad[j]+=abs(z)}}
 let min=d.map((x,i)=>x-rad[i]).reduce((x,y)=>x<y?x:y),pass=min>0n;return{n:g.n,lambda,pass,min:String(min),den:String(S*QQ),mh,ml,cap,rows:n,diag:d.map(String),radius:rad.map(String)}
}

function validateComplete(s,wits){let seen=new Set(),dims={};for(let w of wits){if(seen.has(w.i)||w.i<0||w.i>24)throw Error('duplicate i');seen.add(w.i);let b=s.block(w.n,w.chars);if(b.rep.length!==w.rep.length||JSON.stringify(b.rep)!==JSON.stringify(w.rep)||JSON.stringify(b.sizes)!==JSON.stringify(w.sizes))throw Error('rep');if(w.p?.pass!==true)throw Error('local receipt not pass');let mult=w.chars.x===w.chars.y?1:2;dims[w.n]=(dims[w.n]||0)+mult*b.rep.length}
let expected=[];for(let n=5;n<=8;n++)for(let x of [-1,1])for(let y of [-1,1]){if(x===1&&y===-1)continue;for(let z of x===y?[-1,1]:[0])for(let p of n===8?[-1,1]:[0]){let chars={x,y};if(z)chars.s=z;if(p)chars.p=p;expected.push({n,chars})}}
if(seen.size!==expected.length)throw Error('local witness incomplete '+seen.size+' expected '+expected.length);for(let i=0;i<expected.length;i++){let w=wits.find(a=>a.i===i),e=expected[i];if(w.n!==e.n||JSON.stringify(w.chars)!==JSON.stringify(e.chars))throw Error('expected local block '+i)}
for(let n=5;n<=8;n++)if(dims[n]!==s.words[n].length)throw Error('incomplete rank '+n);return {expected:expected.length,dims}
}

function jointPower(g){let M=g.M;if(!M)return{e:0,res:0,q:[]};let A=g.G.map(r=>Float64Array.from(r,z=>Number(z)/2**36)),x=Float64Array.from({length:M},(_,i)=>Math.sin(i*1.238+1)+Math.cos(i*.438)),y=new Float64Array(M);for(let it=0;it<1000;it++){let z=0;for(let i=0;i<M;i++){let a=0;for(let j=0;j<M;j++)a+=A[i][j]*x[j];y[i]=a;z+=a*a}z=Math.sqrt(z);if(!(z>0))return{e:0,res:0,q:[]};for(let i=0;i<M;i++)x[i]=y[i]/z}let e=0,res=0;for(let i=0;i<M;i++){let a=0;for(let j=0;j<M;j++)a+=A[i][j]*x[j];y[i]=a;e+=a*x[i]}for(let i=0;i<M;i++)res+=(y[i]-e*x[i])**2;return{e,res:Math.sqrt(res),q:Array.from(x,a=>Math.round(a*1e9))}}
function jointRayleigh(g,q,lambda){let v=q.map(BigInt),N=v.reduce((s,x)=>s+x*x,0n),H=0n;for(let i=0;i<v.length;i++)for(let j=0;j<v.length;j++)H+=v[i]*v[j]*g.G[i][j];let z=BigInt(lambda)*(2n**36n)*N-H;return{N:String(N),H:String(H),lambda,margin:String(z),negative:z<0n}}

function combined(witnesses,previous={}){let s=overlapSetup(),complete=validateComplete(s,witnesses),states=s.all(witnesses),out=[];for(let n=7;n<=10;n++){let g=jointGram(s,states,n,previous[n]??null),p=jointPower(g),target=Math.max(288800,Math.min(289000,Math.ceil(p.e+Math.max(10,2*p.res)))),attempts=[],proof;
 for(let l of [...new Set([target,289000,290400])]){let q=jointPSD(g,l,.01);if(!q.pass&&q.failure!=="proposal nonpositive")q=jointPSD(g,l,.1);attempts.push({lambda:l,pass:q.pass,min:q.min,failure:q.failure,negativeControl:q.pass?null:jointRayleigh(g,p.q,l)});if(q.pass){proof=q;break}}
 if(!proof)throw Error("all lambda fail rank "+n+" "+JSON.stringify(attempts));
 let h=14695981039346656037n;for(let r of g.G)for(let z of r){for(let ch of String(z)+",")h=((h^BigInt(ch.charCodeAt(0)))*1099511628211n)&((1n<<64n)-1n)}
 let result={n,k:g.k,M:g.M,same:g.same,cross:g.cross,nonzero:g.nonzero,reused:g.reused,cols:g.cols,gramHash:h.toString(16),power:{e:p.e,res:p.res},attempts,proof};out.push(result);if(typeof notify==='function')notify({n,k:g.k,lambda:proof.lambda,min:proof.min,attempts:attempts.map(x=>({lambda:x.lambda,pass:x.pass}))});}
 return{complete,states:states.map(({q,...v})=>({...v,norm:String(s.words[v.n].reduce((z,x)=>z+BigInt(q[x])**2n,0n))})),out,lambda:Math.max(...out.map(x=>x.proof.lambda))}}

// Fresh replay with strict all local pass: combined(witnesses) ; conditional only by replacing local check for i12 provisional, no physical lower until verified final exact q.
const RSC=2**18, R2=BigInt(RSC)**2n;
function makeLift(b,cut,safety=120){let low=lowLanczos(b,cut,128,16).filter(x=>x.q);let vec=low.map(x=>b.rep.map(m=>Math.round(RSC*Math.sqrt(cut-x.E+safety)*x.q[m])));return {vec,proposal:low.map(x=>({E:x.E,res:x.res}))}}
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

function literalBlock(s,w,n,chars){let b=s.block(n,chars),pc=s.pc,terms=w.coeff.map(([kind,h,z,c])=>({kind,c,h,zmask:z.reduce((m,i)=>m|(1<<i),0),hm:h.reduce((m,i)=>m|(1<<i),0),between:h.length?((1<<h[1])-1)^((1<<(h[0]+1))-1):0})),R=[];
 for(let i=0;i<b.rep.length;i++){let x=b.rep[i],row=new Map;for(let t of terms){let z=t.c*(pc[x&t.zmask]&1?-1:1),y=x;if(t.kind==="K"){if(pc[x&t.hm]!==1)continue;y=x^t.hm;z*=pc[x&t.between]&1?1:-1}let j=b.ix[y];if(j>=0)row.set(j,(row.get(j)??0)+z*b.sg[y])}R.push(row)}for(let i=0;i<R.length;i++)for(let[j,z]of R[i])if(z*b.sizes[i]!==((R[j].get(i)??0)*b.sizes[j]))throw Error("literal weighted symmetry");return{...b,R}
}
function audit8(s,w,x){let b=literalBlock(s,w,x.n,x.chars);if(JSON.stringify(b.rep)!==JSON.stringify(x.rep)||JSON.stringify(b.sizes)!==JSON.stringify(x.sizes)||x.cut!==-5868912||x.scale!==262144)throw Error("witness geometry");let p=exactLocalPSD(b,x.cut,x.vec,100);return {i:x.i,p,method:"literal signed CAR, exact two-limb dot F2^19, reserve100",dim:b.rep.length,rank:x.vec.length}}
