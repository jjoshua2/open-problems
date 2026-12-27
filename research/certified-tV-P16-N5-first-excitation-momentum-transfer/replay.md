# Exact replay implementation for tV4×4 rank5 first excitation author packet

Companion to /agent_notes/tV4x4_rank5_first_excitation_transfer_20261227.md. Hosted JS; no VM/GPU. Reproduce using source and prior anchor rows blob c779c30c5b12c477ee15d9386982abcc4aeebc03, frozen result rows from main packet. Build CAR and full signed D4; alternate control; certify frozen q and exact thresholds. Proposal generation included for provenance but not required. No external writes. 
```js
function build(){
const n=16,cos=[2,0,-2,0],kval=Array.from({length:n},(_,k)=>-cos[k%4]-cos[k>>2]),pop=x=>{let z=0;while(x){x&=x-1;z++}return z},add=(a,b)=>(a+b&3)|(((a>>2)+(b>>2)&3)<<2),minus=a=>(-a&3)|((-(a>>2)&3)<<2),sign=(mask,i)=>pop(mask&((1<<i)-1))%2?-1:1;let words=Array.from({length:n},()=>[]),sector=new Int8Array(65536),index=new Int16Array(65536);
for(let x=0;x<65536;x++)if(pop(x)===5){let k=0;for(let i=0;i<n;i++)if(x>>i&1)k=add(k,i);sector[x]=k;index[x]=words[k].length;words[k].push(x)}
let reps=[0,1,2,5,6,10],K=[],W=[],edges=[],sym=0;for(let k=0;k<16;k++){let d=words[k].length,kk=new Int16Array(d),mat=new Int16Array(d*d);
for(let col=0;col<d;col++){let x=words[k][col],occ=[];for(let i=0;i<n;i++)if(x>>i&1){occ.push(i);kk[col]+=kval[i]}for(let i of occ)for(let j of occ)if(i<j){let a=x^(1<<i),b=a^(1<<j),s=sign(x,i)*sign(a,j);for(let q=0;q<n;q++){let h=add(j,minus(q)),g=add(i,q),w=cos[q%4]+cos[q>>2];if(!w||h===g||(b>>h&1)||(b>>g&1))continue;let c=b|(1<<h),y=c|(1<<g);if(sector[y]!==k)throw Error("momentum");mat[index[y]*d+col]+=s*sign(b,h)*sign(c,g)*w}}}
for(let i=0;i<d;i++)for(let j=0;j<d;j++)if(mat[i*d+j]!==mat[j*d+i])throw Error("sym");K.push(Array.from(kk));W.push(Array.from(mat));edges.push(mat.filter(x=>x!==0).length)}
// independent D4 action on wedge basis, complete signed matrix conjugacy
function perm(k,t){let x=k%4,y=k>>2;if(t&1)[x,y]=[y,x];if(t&2)x=-x;if(t&4)y=-y;return (x&3)|((y&3)<<2)}
for(let k=0;k<16;k++)for(let t=0;t<8;t++){let target=perm(k,t),map=[],sg=[];for(let x of words[k]){let q=[];for(let i=0;i<16;i++)if(x>>i&1)q.push(perm(i,t));let inv=0,y=0;for(let i=0;i<q.length;i++){y|=1<<q[i];for(let j=0;j<i;j++)if(q[j]>q[i])inv++}map.push(index[y]);sg.push(inv%2?-1:1);if(sector[y]!==target)throw Error("D4 K")}
for(let i=0;i<273;i++){if(K[k][i]!==K[target][map[i]])throw Error("D4 kin");for(let j=0;j<273;j++){if(W[k][i*273+j]!==sg[i]*sg[j]*W[target][map[i]*273+map[j]])throw Error("D4 interaction");sym++}}}
return{words,K,W,edges,reps,sym}
}
function alternate(b){
let n=16,F=[2,0,-2,0],coord=k=>[k%4,k>>2],plus=(a,b)=>((a%4+b%4)%4)+4*(((a>>2)+(b>>2))%4),diff=(a,b)=>((a%4-b%4+4)%4)+4*(((a>>2)-(b>>2)+4)%4),pot=k=>F[k%4]+F[k>>2];
let map=new Map(b.words.flatMap((w,k)=>w.map((x,i)=>[x,[k,i]]))),entries=0,pairs=0;
let d=273;for(let k=0;k<16;k++){let AA=new Int16Array(d*d);for(let j=0;j<d;j++){let x=b.words[k][j],o=Array.from({length:16},(_,i)=>i).filter(i=>x>>i&1);for(let u=0;u<5;u++)for(let v=u+1;v<5;v++){let i=o[u],l=o[v],remain=o.filter((_,p)=>p!==u&&p!==v),sg=(u+v-1)%2?-1:1;for(let a=0;a<16;a++)for(let c=a+1;c<16;c++)if(plus(a,c)===plus(i,l)&&!remain.includes(a)&&!remain.includes(c)){let z=pot(diff(a,i))-pot(diff(c,i)),temp=remain.slice(),p=temp.filter(y=>y<c).length;temp.splice(p,0,c);let q=temp.filter(y=>y<a).length;temp.splice(q,0,a);let y=temp.reduce((s,t)=>s+(1<<t),0),[kk,r]=map.get(y);if(kk!==k)throw Error("momentum");AA[r*d+j]+=sg*((p+q)%2?-1:1)*z;pairs++}}}
for(let a=0;a<d*d;a++){if(AA[a]!==b.W[k][a])throw Error("alt CAR mismatch "+k+" "+a);entries++}}
let maxW=0,kinhist={};let edges=[];for(let i=0;i<16;i++){let x=i%4,y=i>>2;edges.push([i,((x+1)&3)+4*y],[i,x+4*((y+1)&3)])}
let hist={};for(let w of map.keys()){let c=edges.filter(([i,j])=>(w>>i&1)&&(w>>j&1)).length;maxW=Math.max(maxW,c);hist[c]=(hist[c]||0)+1}
return{entries,pairs,maxW,hist,edges:edges.length}
}
function certify(b,s,prior){
const n=273,S=2**32,B=65536,D=1000000n,BB=BigInt(B),SS=BigInt(S)**2n,fail=(x,m)=>{if(!x)throw Error(m)},abs=x=>x<0n?-x:x,F=(a,d)=>a/d-(a<0n&&a%d?1n:0n),C=(a,d)=>-F(-a,d),rat=x=>{let [a,d="1"]=x.split("/");return[BigInt(a),BigInt(d)]},gcd=(a,b)=>{a=abs(a);while(b)[a,b]=[b,a%b];return a},fmt=(a,d)=>{let g=gcd(a,d);return String(a/g)+"/"+String(d/g)},ticks=(a,d)=>[String(F(a*1000000000000n,d)),String(C(a*1000000000000n,d))];
let v=s[0].v,vd=v===.1?10n:1n,vn=v===.1?1n:BigInt(v),groups=s.map(a=>a.k),winner=s.filter(a=>a.k!==0).reduce((a,b)=>a.x[0].e<b.x[0].e?a:b);fail(s.find(a=>a.k===0).x[1].e>winner.x[0].e,"screen first belongs k0");
function Ray(k,q){let N=0n,H=0n,T=0n,W=0n,X=q.map(BigInt);for(let i=0;i<n;i++){N+=X[i]**2n;T+=BigInt(b.K[k][i])*X[i]**2n;for(let j=0;j<n;j++)W+=BigInt(b.W[k][i*n+j])*X[i]*X[j]}H=16n*vd*T+vn*W;return{N,H,den:16n*vd*N,T,W}}
let U=Ray(winner.k,winner.x[0].q),Lu=BigInt(Math.floor(winner.x[0].e*1e6)-1),G=BigInt(Math.ceil(winner.x[0].e*1e6)+5001);
fail((G*U.den-U.H*D)*1000n>=5n*D*U.den,"exclusion gate");
let certs=[];
function psd(k,e,q,label){
let norm=q?q.reduce((s,z)=>s+BigInt(z)**2n,0n):1n,den=16n*vd*D*norm,mat=Array.from({length:n},()=>new Float64Array(n)),L=Array.from({length:n},()=>new Float64Array(n));
let Qi=q?q.map(BigInt):null;
function num(i,j){let v0=vn*D*norm*BigInt(b.W[k][i*n+j]);if(i===j)v0+=16n*vd*norm*(D*BigInt(b.K[k][i])-e);if(q)v0+=32n*16n*vd*D*Qi[i]*Qi[j];return v0}
for(let i=0;i<n;i++)for(let j=0;j<=i;j++)mat[i][j]=Number(num(i,j))/Number(den);
let eps=0.0000004;for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let a=mat[i][j]-(i===j?eps:0);for(let l=0;l<j;l++)a-=L[i][l]*L[j][l];if(i===j){fail(a>0, "proposal nonpositive "+label+" "+i+" "+a);L[i][j]=Math.sqrt(a)}else L[i][j]=a/L[j][j]}
let hi=Array.from({length:n},()=>new Float64Array(n)),lo=Array.from({length:n},()=>new Float64Array(n)),maxH=0,maxL=0;
for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let z=Math.round(S*L[i][j]);fail(Number.isSafeInteger(z),"unsafe coefficient");let h=Math.floor(z/B),l=z-B*h;hi[i][j]=h;lo[i][j]=l;maxH=Math.max(maxH,Math.abs(h));maxL=Math.max(maxL,l)}
fail(n*maxH*maxH<2**52&&2*n*maxH*maxL<2**52&&n*maxL*maxL<2**52,"limb accumulation guard");
let diag=Array(n).fill(0n),off=Array(n).fill(0n);
for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let hh=0,hl=0,ll=0;for(let l=0;l<=j;l++){hh+=hi[i][l]*hi[j][l];hl+=hi[i][l]*lo[j][l]+lo[i][l]*hi[j][l];ll+=lo[i][l]*lo[j][l]}fail(Number.isSafeInteger(hh)&&Number.isSafeInteger(hl)&&Number.isSafeInteger(ll),"unsafe final accumulator");let gram=BigInt(hh)*BB**2n+BigInt(hl)*BB+BigInt(ll),r=num(i,j)*SS-den*gram;if(i===j)diag[i]=r;else {off[i]+=abs(r);off[j]+=abs(r)}}
let min=diag.reduce((s,z,i)=>s<z-off[i]?s:z-off[i],diag[0]-off[0]);fail(min>0n,"residual failed "+label+" "+min);certs.push({k,e:String(e),label,rows:n,minResidual:fmt(min,den*SS),margin12:ticks(min,den*SS),maxH,maxL,rank:q?1:0})
}
// lowest winning block, then all other blocks at gate, winner and ground block codim1 at gate.
psd(winner.k,Lu,null,"winning lower");for(let a of s){psd(a.k,G,a.k===winner.k||a.k===0?a.x[0].q:null,"exclusion")}
let ground=prior.find(r=>{let [a,d]=rat(r.V);return a*vd===vn*d}),[gl,gld]=rat(ground.Ltotal),[gu,gud]=rat(ground.Utotal);fail(G*gud>gu*D,"ground under threshold");let gapL=Lu*gud-gu*D,gapLd=D*gud,gapU=U.H*gld-gl*U.den,gapUd=U.den*gld;fail((gapU*gapLd-gapL*gapUd)*1000n<=5n*gapUd*gapLd,"width gate");
let rr={v,winner:winner.k,groundL:ground.Ltotal,groundU:ground.Utotal,oldE1lower:ground.E1lower,oldGap:ground.global_gap_floor12,lowerE1:fmt(Lu,D),upperE1:fmt(U.H,U.den),upperE1ticks:ticks(U.H,U.den),norm:String(U.N),kinetic:String(U.T),interactionScaled:String(U.W),gapLower:fmt(gapL,gapLd),gapUpper:fmt(gapU,gapUd),gapLowerTicks:ticks(gapL,gapLd),gapUpperTicks:ticks(gapU,gapUd),gate:fmt(G,D),exclusionMarginTicks:ticks(G*U.den-U.H*D,D*U.den),certs,qGround:s.find(a=>a.k===0).x[0].q,qWinner:winner.x[0].q};return rr
}
function screen(b,v,k){
let n=273,K=b.K[k],W=b.W[k],A=Array.from({length:n},(_,i)=>[]);for(let i=0;i<n;i++){for(let j=0;j<n;j++){let z=v*W[i*n+j]/16+(i===j?K[i]:0);if(z)A[i].push([j,z])}}
let dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),norm=a=>Math.sqrt(dot(a,a)),mv=x=>A.map(r=>r.reduce((s,[j,z])=>s+z*x[j],0));
let Q=[],alpha=[],beta=[],q=Array.from({length:n},(_,i)=>Math.sin((i+1)*13.7923)+Math.cos((i+1)*.7717)),m=110;let z=norm(q);q=q.map(x=>x/z);
for(let t=0;t<m;t++){Q.push(q);let y=mv(q),a=dot(q,y);alpha.push(a);for(let pass=0;pass<2;pass++)for(let u of Q){let d=dot(u,y);for(let i=0;i<n;i++)y[i]-=d*u[i]}let bb=norm(y);if(t===m-1||bb<1e-13)break;beta.push(bb);q=y.map(x=>x/bb)}
m=Q.length;let T=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>i===j?alpha[i]:Math.abs(i-j)===1?beta[Math.min(i,j)]:0)),R=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>+(i===j)));
for(let sweep=0;sweep<35;sweep++){let mx=0;for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){let a=T[i][j];mx=Math.max(mx,Math.abs(a));if(Math.abs(a)<1e-13)continue;let tau=(T[j][j]-T[i][i])/(2*a),t=Math.sign(tau||1)/(Math.abs(tau)+Math.sqrt(1+tau*tau)),c=1/Math.sqrt(1+t*t),s=t*c;T[i][i]-=t*a;T[j][j]+=t*a;T[i][j]=T[j][i]=0;for(let h=0;h<m;h++){if(h!==i&&h!==j){let x=T[h][i],y=T[h][j];T[h][i]=T[i][h]=c*x-s*y;T[h][j]=T[j][h]=s*x+c*y}let x=R[h][i],y=R[h][j];R[h][i]=c*x-s*y;R[h][j]=s*x+c*y}}if(mx<1e-12)break}
let inds=Array.from({length:m},(_,i)=>i).sort((i,j)=>T[i][i]-T[j][j]).slice(0,5),out=[];for(let p of inds){let u=Array.from({length:n},(_,i)=>Q.reduce((s,q,j)=>s+q[i]*R[j][p],0));let e=T[p][p],r=norm(mv(u).map((x,i)=>x-e*u[i]));out.push({e,r,q:u.map(x=>Math.round(x*1e9))})}return out
}
// Example fixed-rows replay, frozenRows parsed exact JSON from main packet:
function replay(frozenRows,prior){
 let b=build(),alt=alternate(b);let out=[];
 for(let row of frozenRows){
  let L=row.certs[0].e, e=(Number(L)+1.5)/1e6;
  let s=b.reps.map(k=>({v:row.v,k,x:[{e:k===row.winner?e:k===0?e-5:e+5,q:k===0?row.qGround:k===row.winner?row.qWinner:null},{e:e+5}]}));
  let r=certify(b,s,prior);
  if(JSON.stringify(r)!==JSON.stringify(row))throw Error("frozen replay mismatch "+row.v);
  out.push(r)
 }
 return {alt,out}
}
```
