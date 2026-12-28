function verify(B,numeric){
const b=B.blocks[0],q=numeric.rows["0"].q[0].map(BigInt),n=b.words.length,T=10n**12n,F=10n**30n,eps=3300000n*10n**17n; // .00000033 scaled 1e30
const pc=x=>{let v=0;while(x){x&=x-1;v++}return v},occ=x=>Array.from({length:16},(_,i)=>i).filter(i=>x>>i&1),map=new Map(b.words.map((w,i)=>[w,i])),hm=b.W.map((r,i)=>Array.from(r,(x,j)=>10n*BigInt(x)+(i===j?16n*BigInt(b.K[i]):0n)));
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n),apply=(A,v)=>A.map(r=>dot(r,v)),N=dot(q,q),Hq=apply(hm,q),mu=-4052055274n,R=Hq.map((x,i)=>10n**9n*x-16n*mu*q[i]),res=dot(R,R);
if(N!==1000000001599259667n||res!==4056856384814051619761152n)throw Error("prior ray");
function reflection(axis){return b.words.map(w=>{let a=occ(w).map(i=>axis===0?((4-i%4)%4)+4*(i>>2):(i%4)+4*((4-(i>>2))%4)),sign=1;for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)if(a[i]>a[j])sign=-sign;return[map.get(a.reduce((s,i)=>s|(1<<i),0)),BigInt(sign)]})}
let rx=reflection(0),ry=reflection(1),pX=q.every((x,i)=>q[rx[i][0]]===rx[i][1]*x)?1n:q.every((x,i)=>q[rx[i][0]]===-rx[i][1]*x)?-1n:0n,pY=q.every((x,i)=>q[ry[i][0]]===ry[i][1]*x)?1n:q.every((x,i)=>q[ry[i][0]]===-ry[i][1]*x)?-1n:0n;if(!pX||!pY)throw Error("parity not exact");
for(let R of [rx,ry])for(let i=0;i<n;i++)for(let j=0;j<n;j++){let [a,s]=R[i],[c,t]=R[j];if(hm[a][c]!==s*t*hm[i][j])throw Error("commutation")}
let jx=b.words.map(w=>BigInt(occ(w).reduce((s,i)=>s+[0,2,0,-2][i%4],0))),kx=b.words.map(w=>BigInt(occ(w).reduce((s,i)=>s+[-2,0,2,0][i%4],0))),j=q.map((x,i)=>x*jx[i]);if(j.some((x,i)=>j[rx[i][0]]!==-pX*rx[i][1]*x)||j.some((x,i)=>j[ry[i][0]]!==pY*ry[i][1]*x))throw Error("current char");
let seen=new Set,vecs=[];for(let i=0;i<n;i++){if(seen.has(i))continue;let [k,s]=rx[i];seen.add(i);seen.add(k);let c=-pX*s;if(i===k){if(c===1n)vecs.push([[i,1n]])}else vecs.push([[i,1n],[k,c]])}
const comp=(A,v,u)=>v.reduce((s,[i,a])=>s+u.reduce((t,[j,b])=>t+a*b*A[i][j],0n),0n),C=vecs.map(v=>vecs.map(u=>comp(hm,v,u))),g=vecs.map(v=>BigInt(v.length));
let M=C.map((r,i)=>r.map((x,k)=>x+(i===k?32n*g[i]:0n))),prev=1n,pivots=[],polePass=true;
for(let k=0;k<M.length;k++){let p=M[k][k];pivots.push(p);if(p<=0n){polePass=false;break}for(let i=k+1;i<M.length;i++)for(let j=i;j<M.length;j++){let a=p*M[i][j]-M[i][k]*M[k][j];if(a%prev)throw Error("Bareiss");M[i][j]=M[j][i]=a/prev}prev=p}
const lo=-4052055290000n,hi=-4052055274410n,pole=polePass?-2000000000000n:-3216250000000n,d=pole-hi;
let rhs=vecs.map(v=>v.reduce((s,[i,a])=>s+a*j[i],0n)),A=C.map((r,i)=>r.map((x,k)=>Number(x)/16-(i===k?Number(hi)/1e12*Number(g[i]):0))),L=A.map(r=>r.map(()=>0));for(let i=0;i<A.length;i++)for(let k=0;k<=i;k++){let x=A[i][k];for(let t=0;t<k;t++)x-=L[i][t]*L[k][t];if(i===k){if(!(x>0))throw Error("chol");L[i][k]=Math.sqrt(x)}else L[i][k]=x/L[k][k]}let z=[];for(let i=0;i<L.length;i++){let x=Number(rhs[i]);for(let k=0;k<i;k++)x-=L[i][k]*z[k];z[i]=x/L[i][i]}let yv=Array(L.length).fill(0);for(let i=L.length-1;i>=0;i--){let x=z[i];for(let k=i+1;k<L.length;k++)x-=L[k][i]*yv[k];yv[i]=x/L[i][i]}let yr=yv.map(x=>BigInt(Math.round(x))),y=Array(n).fill(0n);for(let i=0;i<vecs.length;i++)for(let [k,a]of vecs[i])y[k]+=a*yr[i];
const fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),hy=apply(hm,y),jY=dot(j,y),yH=dot(y,hy),yN=dot(y,y),Jnorm=dot(j,j),Kx=dot(q,q.map((x,i)=>x*kx[i]));
function form(E){let Q=16n*T,f=2n*jY*Q-yH*T+16n*E*yN,r=j.map((x,i)=>x*Q-hy[i]*T+16n*E*y[i]);return{f,r2:dot(r,r),Q}}
let a=form(lo),c=form(hi);
// normalized response χ=2/N; q-source lower f at L; upper f+r²/d at U
let qlo=fl(2n*a.f*F,a.Q*N),qhi=ce(2n*c.f*F,c.Q*N)+ce(2n*c.r2*T*F,c.Q*c.Q*N*d);
// current source perturbation ≤2* (||Jg||+||Jq||)*||J||eps/d <=256 eps/d
let err=ce(256n*eps*T,d),chi=[qlo-err,qhi+err];if(chi[0]<0n)chi[0]=0n;
let diam=[fl(-Kx*F,N)-16n*eps,ce(-Kx*F,N)+16n*eps],curv=[diam[0]-chi[1],diam[1]-chi[0]],W=[fl(Jnorm*F,N)-128n*eps,ce(Jnorm*F,N)+128n*eps],gap=572063274410n,plain=ce(2n*W[1]*T,gap),selected=ce(2n*W[1]*T,d);
return{dim:n,oddDim:vecs.length,pX:String(pX),pY:String(pY),N:String(N),res:String(res),polePass,pivots:pivots.map(String),jNorm:String(Jnorm),Kx:String(Kx),responseVector:yr.map(String),formL:{f:String(a.f),r2:String(a.r2),Q:String(a.Q)},formU:{f:String(c.f),r2:String(c.r2),Q:String(c.Q)},pole:String(pole),d:String(d),qChi:[qlo,qhi].map(String),chi:chi.map(String),diam:diam.map(String),curv:curv.map(String),flux:curv.map((x,i)=>String(i?ce(x,16n):fl(x,16n))),W:W.map(String),plain:String(plain),selected:String(selected),ratio:String(fl(plain*F,selected)),primary:curv[0]>F/10n||curv[1]<-F/10n,secondary:plain>=2n*selected}
}