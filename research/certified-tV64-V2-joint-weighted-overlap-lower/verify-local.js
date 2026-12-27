// Reproducible local PSD and physical coverage checks. Node.js; no optimizer required.
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict'),crypto=require('node:crypto');
const read=n=>fs.readFileSync(path.join(__dirname,n)),json=n=>JSON.parse(read(n));
const blobSha=b=>crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');
const mf=json('local-manifest.json'),raw=read('prior-V2-fixed.json'),src=read('source.json');assert.equal(blobSha(raw),'d2daba68dbd6ac7fba3485423eec03b03606988c');assert.equal(blobSha(src),'e2c4d7e68908aeef8d2e51fa43793d8177e270d7');
const w=JSON.parse(raw),meta=JSON.parse(src);assert.equal(meta.model,'tV');assert.equal(meta.lattice,'square');assert.equal(meta.n_sites,64);assert.equal(meta.boundary,'P');assert.equal(meta.params.Nf,32);assert.equal(meta.params.V,2);assert.equal(w.alpha,w.q);assert(w.coeff.every(x=>Number.isSafeInteger(x[3])));assert(w.coeff.reduce((s,x)=>s+Math.abs(x[3]),0)<2**50);

function tvSetup(w){
 const N=16,M=1<<N,pc=new Uint8Array(M);for(let i=1;i<M;i++)pc[i]=pc[i&(i-1)]+1;
 const bitmask=a=>a.reduce((s,x)=>s|(1<<x),0),diag=new Float64Array(M),edges=new Map,fwht=a=>{for(let d=1;d<M;d*=2)for(let i=0;i<M;i+=2*d)for(let j=i;j<i+d;j++){let u=a[j],v=a[j+d];a[j]=u+v;a[j+d]=u-v}return a};
 for(let [kind,h,z,c]of w.coeff){let k=bitmask(z);if(kind==="Z")diag[k]+=c;else{let [a,b]=h,ky=a+":"+b,e=edges.get(ky);if(!e){e={a,b,m:(1<<a)|(1<<b),between:((1<<b)-1)^((1<<(a+1))-1),v:new Float64Array(M)};edges.set(ky,e)}e.v[k]+=c}}
 fwht(diag);for(let e of edges.values())fwht(e.v);
 const words=Array.from({length:17},()=>[]);for(let x=0;x<M;x++)words[pc[x]].push(x);
 const actions={};for(let [name,f]of [["x",(x,y)=>[3-x,y]],["y",(x,y)=>[x,3-y]],["s",(x,y)=>[y,x]]]){
  let perm=Array.from({length:N},(_,i)=>{let [x,y]=f(i&3,i>>2);return x+4*y}),dest=new Uint16Array(M),sg=new Int8Array(M);sg[0]=1;
  for(let x=1;x<M;x++){let low=x&-x,i=31-Math.clz32(low),r=x^low,d=dest[r];dest[x]=d|(1<<perm[i]);sg[x]=sg[r]*(pc[d&((1<<perm[i])-1)]&1?-1:1)}actions[name]={dest,sg}}
 const dest=new Uint16Array(M),sg=new Int8Array(M);for(let i=0;i<M;i++){dest[i]=i^65535;sg[i]=pc[i&0xf0f0]&1?-1:1}actions.p={dest,sg};
 function fullrow(x){let r=[[x,diag[x]]];for(let e of edges.values()){if(Boolean(x&(1<<e.a))===Boolean(x&(1<<e.b)))continue;let s=pc[x&e.between]&1?1:-1,h=s*e.v[x];if(h)r.push([x^e.m,h])}return r}
 let sym=0;for(let [name,{dest,sg}]of Object.entries(actions)){for(let x=0;x<M;x++){let y=dest[x];if(dest[y]!==x||sg[x]*sg[y]!==1||diag[x]!==diag[y])throw Error('sym diag '+name);let row=new Map(fullrow(y));for(let [z,h]of fullrow(x)){if(row.get(dest[z])!==h*sg[x]*sg[z])throw Error('sym CAR '+name+' '+x);sym++}}}
 function block(n,chars){let gen=Object.entries(chars).map(([g,s])=>[actions[g],s]),seen=new Uint8Array(M),ix=new Int32Array(M).fill(-1),sg=new Int8Array(M),rep=[],sizes=[];
 for(let x of words[n]){if(seen[x])continue;let q=[x],ph=new Map([[x,1]]),bad=false;for(let i=0;i<q.length;i++){let t=q[i];for(let [g,s]of gen){let y=g.dest[t],z=ph.get(t)*g.sg[t]*s;if(ph.has(y)){if(ph.get(y)!==z)bad=true}else{ph.set(y,z);q.push(y)}}}for(let t of q)seen[t]=1;if(bad)continue;let i=rep.length;rep.push(x);sizes.push(q.length);for(let [t,s]of ph){ix[t]=i;sg[t]=s}}
 let R=[];for(let i=0;i<rep.length;i++){let row=new Map;for(let [y,h]of fullrow(rep[i])){let j=ix[y];if(j>=0)row.set(j,(row.get(j)??0)+h*sg[y])}R.push(row)}for(let i=0;i<R.length;i++)for(let [j,v]of R[i])if(v*sizes[i]!==((R[j].get(i)??0)*sizes[j]))throw Error('weighted H');
 return {n,chars,rep,sizes,ix,sg,R};
 }
 return {pc,diag,edges,words,actions,fullrow,block,sym}
}
function lowLanczos(b,threshold,m=128,nretain=16){
 let n=b.rep.length;if(!n)return[];let rows=b.R.map((r,i)=>Array.from(r).map(([j,v])=>[j,v*Math.sqrt(b.sizes[i]/b.sizes[j])/1e6])),dot=(a,c)=>{let z=0;for(let i=0;i<n;i++)z+=a[i]*c[i];return z},mv=(x,y)=>{for(let i=0;i<n;i++){let z=0;for(let [j,v]of rows[i])z+=v*x[j];y[i]=z}},norm=x=>Math.sqrt(dot(x,x));
 let q=Float64Array.from(b.rep,(_,i)=>Math.sin((i+1)*.81239)+Math.cos((i+1)*1.3719)),z=norm(q);for(let i=0;i<n;i++)q[i]/=z;let Q=[],alpha=[],beta=[],y=new Float64Array(n);
 for(let k=0;k<Math.min(n,m);k++){Q.push(q);mv(q,y);alpha.push(dot(q,y));for(let t=0;t<2;t++)for(let u of Q){let a=dot(u,y);for(let i=0;i<n;i++)y[i]-=a*u[i]}let z=norm(y);if(k===Math.min(n,m)-1||z<1e-13)break;beta.push(z);q=Float64Array.from(y,v=>v/z)}
 let t=alpha.slice(),e=beta.concat([0]),a=t.length,V=Array.from({length:a},(_,i)=>Float64Array.from({length:a},(_,j)=>+(i===j)));
 for(let l=0;l<a;l++){let it=0;for(;;){let h=l;for(;h<a-1;h++)if(Math.abs(e[h])<=1e-14*(Math.abs(t[h])+Math.abs(t[h+1])+1))break;if(h===l)break;if(++it>200)throw Error('QL');let g=(t[l+1]-t[l])/(2*e[l]),r=Math.hypot(g,1);g=t[h]-t[l]+e[l]/(g+(g>=0?r:-r));let s=1,c=1,p=0,i;
 for(i=h-1;i>=l;i--){let f=s*e[i],b=c*e[i];r=Math.hypot(f,g);e[i+1]=r;if(r===0){t[i+1]-=p;e[h]=0;break}s=f/r;c=g/r;g=t[i+1]-p;r=(t[i]-g)*s+2*c*b;p=s*r;t[i+1]=g+p;g=c*r-b;for(let k=0;k<a;k++){let x=V[k][i+1];V[k][i+1]=s*V[k][i]+c*x;V[k][i]=c*V[k][i]-s*x}}
 if(r===0&&i>=l)continue;t[l]-=p;e[l]=g;e[h]=0}}
 let ids=Array.from({length:a},(_,i)=>i).sort((i,j)=>t[i]-t[j]).slice(0,nretain);return ids.map(j=>{let u=new Float64Array(n);for(let k=0;k<a;k++)for(let i=0;i<n;i++)u[i]+=Q[k][i]*V[k][j];mv(u,y);let E=dot(u,y),res=0;for(let i=0;i<n;i++)res+=(y[i]-E*u[i])**2;let ret={E:E*1e6,res:Math.sqrt(res)*1e6};if(ret.E<threshold){let q=new Float64Array(65536);for(let x=0;x<q.length;x++)if(b.ix[x]>=0)q[x]=b.sg[x]*u[b.ix[x]]/Math.sqrt(b.sizes[b.ix[x]]);ret.q=q}return ret});
}
function screenTV(w,threshold=-6068912){let s=tvSetup(w),states=[],blocks=[];for(let n=5;n<=8;n++){for(let x of [-1,1])for(let y of [-1,1]){if(x===1&&y===-1)continue;for(let z of x===y?[-1,1]:[0])for(let p of n===8?[-1,1]:[0]){let chars={x,y};if(z)chars.s=z;if(p)chars.p=p;let b=s.block(n,chars),lc=lowLanczos(b,threshold,128,16);blocks.push({n,chars,dim:b.rep.length,vals:lc.map(v=>({E:v.E,res:v.res}))});for(let [i,v]of lc.entries())if(v.q){states.push({n,chars,i,...v});if(x!==y){let q2=new Float64Array(65536),a=s.actions.s;for(let m of s.words[n])q2[a.dest[m]]=a.sg[m]*v.q[m];states.push({n,chars:{...chars,x:y,y:x},i,E:v.E,res:v.res,q:q2})}}} }if(typeof notify==='function')notify({n,blocks:blocks.filter(z=>z.n===n).length,states:states.length})}
 for(let a of [...states])if(a.n<8){let q=new Float64Array(65536),g=s.actions.p;for(let m of s.words[a.n])q[g.dest[m]]=g.sg[m]*a.q[m];states.push({n:16-a.n,chars:{...a.chars,PH:true},i:a.i,E:a.E,res:a.res,q})}
 return {sym:s.sym,blocks,states,pc:s.pc}
}
function jointScreen(S,deltaGrid,B=-6268912){
 let {states,pc}=S,result=[];
 for(let n=7;n<=10;n++){
 let cols=[];for(let t=0;t<16;t++)for(let [i,a]of states.entries())if(a.n===n-pc[t])cols.push({t,i,a});
 let N=cols.length,cross=Array.from({length:N},()=>new Float64Array(N));for(let i=0;i<N;i++){let l=cols[i];for(let j=0;j<N;j++){let r=cols[j],z=0;for(let m=0;m<4096;m++)z+=l.a.q[r.t+(m<<4)]*r.a.q[m+(l.t<<12)];cross[i][j]=z}}
 for(let d of deltaGrid){let C=cols.map((c,i)=>({i,w:Math.max(0,B+d-c.a.E)})).filter(c=>c.w>0),k=C.length,M=2*k;if(!k){result.push({n,d,cols:0,reserve:2*d});continue}
 let A=Array.from({length:M},()=>new Float64Array(M));for(let i=0;i<k;i++){A[i][i]=A[k+i][k+i]=C[i].w;for(let j=0;j<k;j++){let v=Math.sqrt(C[i].w*C[j].w)*cross[C[i].i][C[j].i];A[i][k+j]=A[k+j][i]=v}}
 let x=Float64Array.from({length:M},(_,i)=>Math.sin(i*1.238+1)+Math.cos(i*.438)),y=new Float64Array(M),e=0,res=0;for(let it=0;it<300;it++){let z=0;for(let i=0;i<M;i++){let v=0;for(let j=0;j<M;j++)v+=A[i][j]*x[j];y[i]=v;z+=v*v}z=Math.sqrt(z);for(let i=0;i<M;i++)x[i]=y[i]/z}
 for(let i=0;i<M;i++){let v=0;for(let j=0;j<M;j++)v+=A[i][j]*x[j];y[i]=v;e+=v*x[i]}for(let i=0;i<M;i++)res+=(y[i]-e*x[i])**2;result.push({n,d,cols:k,lambda:e,res:Math.sqrt(res),reserve:2*d-e})
 }if(typeof notify==='function')notify({n,rows:result.filter(r=>r.n===n)})}
 return result;
}


const RSC=2**18, R2=BigInt(RSC)**2n;
function makeLift(b,cut,safety=120){let low=lowLanczos(b,cut,128,16).filter(x=>x.q);let vec=low.map(x=>b.rep.map(m=>Math.round(RSC*Math.sqrt(cut-x.E+safety)*x.q[m])));return {vec,proposal:low.map(x=>({E:x.E,res:x.res}))}}
function exactLocalPSD(b,cut,vec,reserve=1){
 let n=b.rep.length,g=b.sizes,gv=vec.map(q=>q.map((z,i)=>z*g[i]));if(vec.some(q=>q.length!==n))throw Error('size');
 let A=Array.from({length:n},()=>new Float64Array(n)),D=BigInt(cut),gn=gv.map(q=>q.map(BigInt)),gs=g.map(BigInt);
 for(let i=0;i<n;i++){for(let [j,v]of b.R[i])if(j<=i)A[i][j]=v*g[i];A[i][i]-=cut*g[i]+reserve;for(let j=0;j<=i;j++){let z=0;for(let h=0;h<gv.length;h++)z+=gv[h][i]*gv[h][j];A[i][j]+=z/Number(R2)}}
 // In-place ordinary Cholesky; proposal only.
 for(let i=0;i<n;i++){let a=A[i];for(let j=0;j<=i;j++){let c=A[j],v=a[j];for(let k=0;k<j;k++)v-=a[k]*c[k];if(i===j){if(v<=0)return {pass:false,reason:'proposal not PD',row:i,pivot:v,n};a[j]=Math.sqrt(v)}else a[j]=v/c[j]}}
 const F=2**20,FS=BigInt(F)**2n,base=2**16,BB=BigInt(base),hi=Array.from({length:n},()=>new Int32Array(n)),lo=Array.from({length:n},()=>new Int32Array(n));let H=0,Q=0;
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let z=Math.round(F*A[i][j]);if(!Number.isSafeInteger(z))throw Error('factor integer');let u=Math.floor(z/base),v=z-u*base;hi[i][j]=u;lo[i][j]=v;H=Math.max(H,Math.abs(u));Q=Math.max(Q,v)}
 if(n*H*H>=2**52||2*n*H*Q>=2**52||n*Q*Q>=2**52)return {pass:false,reason:'limb guard',maxH:H,maxL:Q,n};
 let diag=Array(n).fill(0n),off=Array(n).fill(0n),abs=x=>x<0n?-x:x,entries=0;
 for(let i=0;i<n;i++){let hiI=hi[i],loI=lo[i],ri=b.R[i];for(let j=0;j<=i;j++){let hiJ=hi[j],loJ=lo[j],hh=0,hl=0,ll=0;for(let k=0;k<=j;k++){hh+=hiI[k]*hiJ[k];hl+=hiI[k]*loJ[k]+loI[k]*hiJ[k];ll+=loI[k]*loJ[k]}if(![hh,hl,ll].every(Number.isSafeInteger))throw Error('dot');
 let target=(BigInt(ri.get(j)??0)*gs[i]-(i===j?D*gs[i]:0n))*R2;for(let q of gn)target+=q[i]*q[j];let v=target*FS-R2*(BigInt(hh)*BB*BB+BigInt(hl)*BB+BigInt(ll));if(i===j)diag[i]=v;else{off[i]+=abs(v);off[j]+=abs(v)}entries++}}
 let min=diag[0]-off[0];for(let i=1;i<n;i++)if(diag[i]-off[i]<min)min=diag[i]-off[i];return {pass:min>0n,n,entries,maxH:H,maxL:Q,marginNum:String(min),marginDen:String(R2*FS),marginApprox:Number(min)/Number(R2*FS)}
}
function plannedBlocks(){let out=[];for(let n=5;n<=8;n++)for(let x of [-1,1])for(let y of [-1,1]){if(x===1&&y===-1)continue;for(let z of x===y?[-1,1]:[0])for(let p of n===8?[-1,1]:[0]){let chars={x,y};if(z)chars.s=z;if(p)chars.p=p;out.push({n,chars})}}return out}


function exactLocalPSDDirected(b,cut,vec,reserve=10){
 let n=b.rep.length,g=b.sizes,gv=vec.map(q=>q.map((z,i)=>z*g[i]));if(vec.some(q=>q.length!==n))throw Error('size');
 let A=Array.from({length:n},()=>new Float64Array(n)),D=BigInt(cut),gn=gv.map(q=>q.map(BigInt)),gs=g.map(BigInt);
 for(let i=0;i<n;i++){for(let [j,v]of b.R[i])if(j<=i)A[i][j]=v*g[i];A[i][i]-=cut*g[i]+reserve;for(let j=0;j<=i;j++){let z=0;for(let h=0;h<gv.length;h++)z+=gv[h][i]*gv[h][j];A[i][j]+=z/Number(R2)}}
 for(let i=0;i<n;i++){let a=A[i];for(let j=0;j<=i;j++){let c=A[j],v=a[j],k=0;for(;k+3<j;k+=4)v-=a[k]*c[k]+a[k+1]*c[k+1]+a[k+2]*c[k+2]+a[k+3]*c[k+3];for(;k<j;k++)v-=a[k]*c[k];if(i===j){if(v<=0)return {pass:false,reason:'proposal not PD',row:i,pivot:v,n};a[j]=Math.sqrt(v)}else a[j]=v/c[j]}}
 const F=2**20,FS=BigInt(F)**2n,Q=Array.from({length:n},()=>new Float64Array(n));let B=0n,maxZ=0;
 for(let i=0;i<n;i++){let sum=0n;for(let j=0;j<=i;j++){let z=Math.round(F*A[i][j]);if(!Number.isSafeInteger(z))throw Error('factor integer');Q[i][j]=z;let v=BigInt(z);sum+=v*v;maxZ=Math.max(maxZ,Math.abs(z))}if(sum>B)B=sum}
 // IEEE binary64 arithmetic, normal finite integer-valued operations. For any row pair,
 // forward dot error <= gamma_(2n+1)*sum |z_i z_j| <= (2n+1)B/(2^53-(2n+1)).
 // Four partial accumulators and final sum are covered by the same conservative count.
 const op=BigInt(2*n+1),den=(1n<<53n)-op;if(den<=0n)throw Error('gamma denominator');let err=(op*B+den-1n)/den;
 if(B>1n<<100n)throw Error('normal range guard');let diag=Array(n).fill(0n),off=Array(n).fill(0n),abs=x=>x<0n?-x:x,entries=0;
 for(let i=0;i<n;i++){let a=Q[i],ri=b.R[i];for(let j=0;j<=i;j++){let c=Q[j],s0=0,s1=0,s2=0,s3=0,k=0;
 for(;k+3<=j;k+=4){s0+=a[k]*c[k];s1+=a[k+1]*c[k+1];s2+=a[k+2]*c[k+2];s3+=a[k+3]*c[k+3]}for(;k<=j;k++)s0+=a[k]*c[k];let approx=(s0+s1)+(s2+s3);if(!Number.isFinite(approx)||!Number.isInteger(approx))throw Error('normal integer dot');
 let target=(BigInt(ri.get(j)??0)*gs[i]-(i===j?D*gs[i]:0n))*R2;for(let q of gn)target+=q[i]*q[j];let v=target*FS-R2*BigInt(approx),e=R2*err;if(i===j)diag[i]=v-e;else{off[i]+=abs(v)+e;off[j]+=abs(v)+e}entries++}}
 let min=diag[0]-off[0];for(let i=1;i<n;i++)if(diag[i]-off[i]<min)min=diag[i]-off[i];return {pass:min>0n,n,entries,method:"IEEE754 forward-dot outward integer error",reserve,F,maxZ,maxRowNorm2:String(B),errorDot:String(err),marginNum:String(min),marginDen:String(R2*FS),marginApprox:Number(min)/Number(R2*FS)}
}


function exactCoverageAndRanks(w){
 const key=(k,h,z)=>k+":"+h.slice().sort((a,b)=>a-b).join(",")+":"+z.slice().sort((a,b)=>a-b).join(","),g=new Map,h=new Map;const add=(M,k,v)=>M.set(k,(M.get(k)??0)+v),pos=(x,y)=>(x&7)+8*(y&7),N=64;
 const edge=new Set;for(let y=0;y<8;y++)for(let x=0;x<8;x++)for(let [a,b]of [[1,0],[0,1]])edge.add([pos(x,y),pos(x+a,y+b)].sort((a,b)=>a-b).join(","));if(edge.size!==128)throw Error('physical bond geometry');
 for(let o=0;o<2;o++)for(let y=0;y<8;y++)for(let x=0;x<8;x++){
  function map(i,s){let [u,v]=[i&3,(i>>2)+s];return o?pos(x+v,y+u):pos(x+u,y+v)}
  for(let shift=0;shift<2;shift++){let set=new Set(Array.from({length:16},(_,i)=>map(i,shift)));if(set.size!==16)throw Error('injective');for(let [k,a,b,c]of w.coeff){let ky=key(k,a.map(i=>map(i,shift)),b.map(i=>map(i,shift)));add(h,ky,c);if(shift===0)add(g,ky,c)}}
 }
 let counts={keys:g.size,nonzero:0,hopping:0,density:0};for(let [k,v]of g){let [t,a,b]=k.split(":"),expect=(t==="K"&&b===""&&edge.has(a))?4*w.Q*w.alpha:(t==="Z"&&a===""&&edge.has(b))?w.Q*w.V*w.q:0;if(v!==expect||h.get(k)!==2*v)throw Error('translation '+k);if(v){counts.nonzero++;if(t==="K")counts.hopping++;else counts.density++}}
 for(let [k,v]of h)if(v!==2*(g.get(k)??0))throw Error('extra overlap key');if(counts.hopping!==128||counts.density!==128)throw Error('coverage');
 const B=Math.min(...w.B),Br=n=>w.B[Math.min(n,16-n)],rank=[];for(let n=0;n<=20;n++){let m=Infinity,wit=null;for(let h=0;h<=4;h++)for(let t=0;t<=4;t++){let q=n-h-t;if(q<0||q>12)continue;let v=Br(n-h)+Br(n-t);if(v<m){m=v;wit=[h,q,t]}}rank.push({n,lower:m,reserve:m-2*B,wit})}
 const reserve=11200,target=2*B+reserve,den=4*w.q*w.Q,num=den+target;return {counts,rank,B,reserve,target,lower:[num,den],gain:[reserve,den],minInherited:Math.min(...rank.filter(x=>x.n<=6||x.n>=14).map(x=>x.reserve)),localPairs:{single:24,union:31,overlap:17},sourceSemantics:"E=K+(V/4)Σzz+V N/2 after fixed half rank"}
}
const s=tvSetup(w),plan=plannedBlocks();assert.equal(plan.length,25);assert.equal(mf.blocks.length,25);let dims={};
for(let i=0;i<plan.length;i++){
 let spec=mf.blocks[i],braw=read(spec.file);assert.equal(blobSha(braw),spec.sha);let p=JSON.parse(braw),z=plan[i];assert.equal(p.i,i);assert.equal(p.n,z.n);assert.deepEqual(p.chars,z.chars);assert.equal(p.cut,-6118912);assert.equal(p.scale,262144);assert(p.vec.every(q=>q.every(Number.isSafeInteger)));
 let b=s.block(z.n,z.chars);assert.deepEqual(p.rep,b.rep);assert.deepEqual(p.sizes,b.sizes);dims[z.n]=(dims[z.n]??0)+b.rep.length*(z.chars.x!==z.chars.y?2:1);
 let out=p.p.method==='IEEE754 forward-dot outward integer error'?exactLocalPSDDirected(b,p.cut,p.vec,p.p.reserve):exactLocalPSD(b,p.cut,p.vec,p.p.marginApprox>1?10:1);
 assert(out.pass,JSON.stringify({i,out}));console.log(JSON.stringify({i,out}));
}
assert.deepEqual(dims,{5:4368,6:8008,7:11440,8:12870});
const C=exactCoverageAndRanks(w);assert.equal(C.minInherited,11202);assert.equal(C.target,-12526624);assert.equal(C.counts.hopping,128);assert.equal(C.counts.density,128);console.log(JSON.stringify({dims,coverage:C}));
