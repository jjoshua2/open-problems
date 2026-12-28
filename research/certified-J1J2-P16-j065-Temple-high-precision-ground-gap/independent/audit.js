function audit(trials,rows,priorBlocks){
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n},W=[];for(let w=0;w<65536;w++)if(pop(w)===8)W.push(w);
const f=(x,y)=>((x+4)%4)+4*((y+4)%4),perms={x:i=>f(-(i%4),i>>2),y:i=>f(i%4,-(i>>2)),s:i=>f(i>>2,i%4)};
function image(w,p){let v=0;while(w){let b=w&-w,i=31-Math.clz32(b);v|=1<<p[i];w-=b;}return v}
let maps={};for(let [k,p]of Object.entries(perms)){let a=new Uint16Array(65536),pp=Array.from({length:16},(_,i)=>p(i));for(let w of W)a[w]=image(w,pp);maps[k]=a}
let trans=Array.from({length:16},(_,s)=>{let a=new Uint16Array(65536),p=Array.from({length:16},(_,i)=>f(i%4+(s&3),(i>>2)+(s>>2)));for(let w of W)a[w]=image(w,p);return a});
let bonds=[],used=new Set;for(let y=0;y<4;y++)for(let x=0;x<4;x++)for(let[dx,dy,c]of [[1,0,20],[0,1,20],[1,1,13],[1,-1,13]]){let a=f(x,y),b=f(x+dx,y+dy),k=[a,b].sort((a,b)=>a-b).join();if(used.has(k))throw Error("bond dup");used.add(k);bonds.push([a,b,c])}
if(bonds.length!==64)throw Error("bonds");let countFlip=0;const Hrows=new Map;for(let w of W){let d=0,off=[];for(let[a,b,c]of bonds){let v=w&(1<<a),z=w&(1<<b);if(Boolean(v)!==Boolean(z)){d-=c;off.push([w^(1<<a)^(1<<b),2*c]);countFlip++}else d+=c;}Hrows.set(w,{d,off})}
function orbit(r){let ix=new Int16Array(65536).fill(-1),ph=new Int8Array(65536),seen=new Set,reps=[],norm=[],conflict=0;for(let w of W){if(seen.has(w))continue;let m=new Map,bad=false;for(let a=0;a<(1<<r.ops.length);a++){let v=w,p=0;for(let j=0;j<r.ops.length;j++)if(a>>j&1){v=maps[r.ops[j]][v];if(r.r>>j&1)p+=2;}
for(let s=0;s<16;s++){let q=trans[s][v],phase=(p+(s&3)*(r.k&3)+(s>>2)*(r.k>>2))&3;for(let flip=0;flip<2;flip++){let u=flip?65535^q:q,z=(phase+2*r.f*flip)&3;if(m.has(u)&&m.get(u)!==z)bad=true;else m.set(u,z)}}}
for(let q of m.keys())seen.add(q);if(bad){conflict+=m.size;continue}let i=reps.length;reps.push(w);norm.push(m.size);for(let [q,p]of m){ix[q]=i;ph[q]=p}}
if(seen.size!==12870||reps.join()!==r.rep.join()||norm.join()!==r.norm.join())throw Error("orbit "+r.id);
for(let w of W){let i=ix[w];if(i<0)continue;for(let [z,k]of [[trans[1][w],r.k&3],[trans[4][w],r.k>>2],[65535^w,2*r.f],...r.ops.map((op,j)=>[maps[op][w],2*(r.r>>j&1)])])if(ix[z]!==i||((ph[z]-ph[w]-k)&3))throw Error("character");}
return{ix,ph,reps,norm,conflict}
}
function fullVec(q,r){let a=orbit(r),v=Array(65536).fill(0n);for(let w of W)if(a.ix[w]>=0){let p=a.ph[w];if(p%2)throw Error("complex");v[w]=BigInt(q[a.ix[w]])*(p===0?1n:-1n)}let raised=new Map,lowered=new Map,h=Array(65536).fill(0n),N=0n,H=0n,K=0n;
for(let w of W){let x=v[w];N+=x*x;let row=Hrows.get(w);h[w]+=BigInt(row.d)*x;for(let [z,c]of row.off)h[z]+=BigInt(c)*x;for(let i=0;i<16;i++)if(w&(1<<i)){let z=w^(1<<i);lowered.set(z,(lowered.get(z)||0n)+x)}else{let z=w|(1<<i);raised.set(z,(raised.get(z)||0n)+x)}}
if([...raised.values(),...lowered.values()].some(x=>x))throw Error("spin");for(let w of W){H+=v[w]*h[w];K+=h[w]*h[w]}return{v,h,N,H,K,...a}}
let ar=priorBlocks.find(x=>x.id==="A-C2"),br=priorBlocks.find(x=>x.id==="B-C2"),vec=[fullVec(trials.A.q,ar),fullVec(trials.B.q,br)],cross=0n,crossH=0n;for(let w of W){cross+=vec[0].v[w]*vec[1].v[w];crossH+=vec[0].v[w]*vec[1].h[w]}if(cross||crossH)throw Error("orthogonality");
let F=10n**15n,P=10n**12n,fl=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),ce=(n,d)=>-fl(-n,d),results=[];
for(let[i,x]of vec.entries()){let r=rows.rows[i],N=x.N,H=x.H,K=x.K,V=N*K-H*H,pole=BigInt(r.pole),d=80n*pole*N-P*H,no=80n*pole*H-P*K,de=80n*d;if(d<=0n||V<0n)throw Error("Temple");let L=fl(no*F,de),U=ce(H*F,80n*N);for(let[k,v]of Object.entries({N,H,HH:K,varianceNumerator:V,poleDen:d,templeNumerator:no,templeDenominator:de}))if(String(v)!==r[k])throw Error(k);if([L,U].map(String).join()!==r.interval.join()||x.conflict!==r.conflict)throw Error("ticks");results.push({N,H,K,V,pole,d,no,de,L,U,raw:[4n*L,4n*U],conflict:x.conflict,reps:x.reps.length,links:countFlip})}
// Fresh independent direct-product orbit matrices and positive certificates for all prior poles (no eigenvalue estimates as premises).
function matrix(r,a){let n=r.n,m=r.m,re=Array.from({length:n},()=>new Int32Array(n)),im=Array.from({length:n},()=>new Int32Array(n));
for(let w of W){let i=a.ix[w];if(i<0)continue;let row=Hrows.get(w);re[i][i]+=row.d;for(let[z,c]of row.off){let j=a.ix[z];if(j<0)continue;let p=(a.ph[z]-a.ph[w]+4)&3;if(p===0)re[i][j]+=c;else if(p===2)re[i][j]-=c;else im[i][j]+=p===1?c:-c;}}
let mat=Array.from({length:m},()=>new Float64Array(m));let g=Array.from({length:m},(_,i)=>a.norm[i%n]);for(let i=0;i<n;i++)for(let j=0;j<n;j++){if(re[i][j]!==re[j][i]||im[i][j]!==-im[j][i])throw Error("Hermitian");mat[i][j]=re[i][j];if(r.imag){mat[i+n][j+n]=re[i][j];mat[i+n][j]=im[i][j];mat[i][j+n]=-im[i][j]}else if(im[i][j])throw Error("imag");}
for(let i=0;i<m;i++)for(let j=0;j<m;j++){mat[i][j]=100*mat[i][j]-(i===j?8*r.cut*g[i]:0)+r.lift.reduce((s,v)=>s+v[i]*v[j],0);if(!Number.isSafeInteger(mat[i][j]))throw Error("matrix safe")}return{mat,g}}
function cert(r,a){let {mat,g}=matrix(r,a),m=r.m,L=mat.map((r,i)=>Float64Array.from(r,(v,j)=>v-(i===j?32*g[i]:0)));for(let i=0;i<m;i++)for(let j=0;j<=i;j++){let z=L[i][j];for(let k=0;k<j;k++)z-=L[i][k]*L[j][k];if(i===j){if(!(z>0))throw Error("proposal fail "+r.id);L[i][j]=Math.sqrt(z)}else L[i][j]=z/L[j][j]}
let control=r.controls[0],f=control.F,Q=L.map((r,i)=>Int32Array.from(r.slice(0,i+1),x=>Math.round(x*f))),max=0;for(let q of Q)for(let x of q)max=Math.max(max,Math.abs(x));if(m*max*max>=2**52||max!==control.max)throw Error("dot guard "+r.id);
let w=control.weighted?control.weighted.q.map(BigInt):Array(m).fill(1n),D=Array(m).fill(0n),un=Array(m).fill(0n),weighted=Array(m).fill(0n);
for(let i=0;i<m;i++)for(let j=0;j<=i;j++){let s=0;for(let k=0;k<=j;k++)s+=Q[i][k]*Q[j][k];let z=mat[i][j]*f*f-s;if(!Number.isSafeInteger(z))throw Error("res safe");let v=BigInt(z);if(i===j){D[i]=v;un[i]+=v;weighted[i]+=v*w[i]}else{let a=v<0n?-v:v;un[i]-=a;un[j]-=a;weighted[i]-=a*w[j];weighted[j]-=a*w[i]}}
let mn=un.reduce((a,b)=>a<b?a:b),wm=weighted.reduce((a,b)=>a<b?a:b);if(String(mn)!==control.min||wm<=0n||control.weighted&&(String(wm)!==control.weighted.min||weighted.map(String).join()!==control.weighted.rows.join()))throw Error("positive "+r.id);return{id:r.id,n:r.n,k:r.k,f:r.f,r:r.r,star:r.star||1,rank:r.lift.length,cut:r.cut,m,entries:m*(m+1)/2,min:mn,weightedMin:wm}}
let proofs=[],ids=new Set;for(let r of priorBlocks){let a=orbit(r),p=cert(r,a);proofs.push(p);if(r.id.startsWith("C2")){let k=[r.k,r.f,r.r].join();if(ids.has(k))throw Error("sector duplicate");ids.add(k)}}
const dim=proofs.filter(x=>x.id.startsWith("C2")).reduce((s,x)=>s+x.n*x.star,0)+ar.n+br.n;
if(dim!==12870||proofs.length!==39||proofs.filter(x=>x.rank===1).length!==2||proofs.some(x=>x.id.startsWith("C2")&&x.cut!==-8545)||proofs.find(x=>x.id==="B-L1").cut!==-8566)throw Error("complete pole");
let gap=[results[1].L-results[0].U,results[1].U-results[0].L],next=-8545000000000000n-results[1].U;
if(gap.map(String).join()!==rows.gap.join()||String(next)!==rows.nextSeparation)throw Error("gap");
return JSON.parse(JSON.stringify({states:W.length,bonds:bonds.length,dim,proofs,entries:proofs.reduce((s,p)=>s+p.entries,0),cross,crossH,results,gap,next,primary:true,secondary:true},(_,x)=>typeof x==="bigint"?String(x):x))
}