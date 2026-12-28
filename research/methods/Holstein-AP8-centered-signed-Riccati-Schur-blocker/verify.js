function ap8Build(M,periodic=false){const L=8,Np=4,pc=m=>m.toString(2).split("1").length-1,masks=Array.from({length:256},(_,m)=>m).filter(m=>pc(m)===4),sign=(m,i)=>pc(m&((1<<i)-1))%2?-1:1,B=M+1,pow=Array.from({length:8},(_,i)=>B**i),BigKey=B**8,perm=[];for(let s of [1,-1])for(let a=0;a<8;a++)perm.push(Array.from({length:8},(_,i)=>(a+s*i+8)%8));let transforms=new Map,representatives=[];for(let m of masks){let ms=perm.map(p=>p.reduce((x,j,i)=>x|((m>>i&1)<<j),0)),rep=Math.min(...ms),ps=perm.filter((p,i)=>ms[i]===rep).map(p=>p.map(j=>pow[j]));transforms.set(m,{rep,ps,size:new Set(ms).size});if(m===rep)representatives.push(m)}let hop=new Map;for(let m of masks){let r=[];for(let i=0;i<8;i++){let j=(i+1)%8;for(let[a,b]of [[i,j],[j,i]])if((m>>a&1)&&!(m>>b&1)){let u=m^(1<<a),v=u|(1<<b),t=-(i===7&&!periodic?-1:1)*sign(m,a)*sign(u,b);if(t!==-1)throw Error("CAR seam");r.push(v)}}hop.set(m,r)}
let cid=(m,t)=>{let z=transforms.get(m),min=Infinity;for(let p of z.ps){let k=0;for(let j=0;j<8;j++)k+=p[j]*t[j];if(k<min)min=k}return z.rep*BigKey+min},rows=[],keys=new Map,tuples=[];function enumerate(r,t){if(t.length===7){tuples.push([...t,r]);return}for(let i=0;i<=r;i++)enumerate(r-i,[...t,i])}for(let r=0;r<=M;r++)enumerate(r,[]);for(let t of tuples){let r=t.reduce((a,b)=>a+b,0),k=t.reduce((s,v,i)=>s+v*pow[i],0);for(let m of representatives){let id=m*BigKey+k;if(cid(m,t)!==id)continue;let z=transforms.get(m),stab=new Set(z.ps.map(p=>p.reduce((s,c,i)=>s+c*t[i],0))).size,weight=z.size*stab;keys.set(id,rows.length);rows.push({m,t,r,weight})}}
let total=rows.reduce((s,r)=>s+r.weight,0),expected=70*tuples.length;if(total!==expected)throw Error("orbit cover");let lookup=(m,t)=>{let i=keys.get(cid(m,t));if(i===undefined)throw Error("missing orbit");return i};return{M,rows,total,representatives,masks,hop,lookup}}

function ap8Num(b,steps=300,tau=0){
let {M,rows,hop,lookup}=b,N=rows.length,diag=new Float64Array(N),nb=new Int32Array(N*24).fill(-1),weights=new Float64Array(N*24),x=new Float64Array(N),y=new Float64Array(N),F=[1];for(let i=1;i<=M;i++)F.push(F[i-1]*i);
for(let [i,{m,t,r}]of rows.entries()){
 diag[i]=r-4.5-(r===M?tau:0);let l=0,O=i*24;for(let j of hop.get(m)){nb[O+l]=lookup(j,t);weights[O+l++]=1;}
 let SG=1;for(let h=0;h<8;h++){let sign=m>>h&1?1:-1;if(sign<0&&t[h]%2)SG=-SG;
 if(t[h]){let u=t.slice();u[h]--;nb[O+l]=lookup(m,u);weights[O+l++]=.75*sign*Math.sqrt(t[h])}
 if(r<M){let u=t.slice();u[h]++;nb[O+l]=lookup(m,u);weights[O+l++]=.75*sign*Math.sqrt(t[h]+1)}
 }if(l>24)throw Error("degree");x[i]=SG*.65**r/Math.sqrt(t.reduce((s,v)=>s*F[v],1))*Math.sqrt(hop.get(m).length)
}
let sh=M+8;
for(let k=0;k<steps;k++){let norm=0;for(let i=0;i<N;i++){let z=(sh-diag[i])*x[i],off=i*24;for(let l=0;l<24;l++){let j=nb[off+l];if(j<0)break;z+=weights[off+l]*x[j]}y[i]=z;norm=Math.max(norm,Math.abs(z));}for(let i=0;i<N;i++)y[i]/=norm;[x,y]=[y,x]}
let h=0,nn=0,top=0,min=Infinity,max=-Infinity;for(let i=0;i<N;i++){let v=diag[i]*x[i];for(let l=0;l<24;l++){let j=nb[i*24+l];if(j<0)break;v-=weights[i*24+l]*x[j]}nn+=x[i]*x[i]*rows[i].weight;h+=x[i]*v*rows[i].weight;if(rows[i].r===M)top+=rows[i].weight*x[i]*x[i]}
let q=rows.map(({t},i)=>String(BigInt(Math.round(x[i]*Math.sqrt(t.reduce((s,v)=>s*F[v],1))*1e10))));return {q,e:h/nn,top:top/nn};
}
function ap8Exact(b,Q,tauN=0n,tauD=1n){
let {M,rows,hop,lookup}=b,Qv=Q.map(BigInt),F=[1n],N=0n,H=0n,top=0n,fail=0;if(Q.length!==rows.length)throw Error("q");
for(let i=1;i<=M;i++)F.push(F[i-1]*BigInt(i));
for(let [i,{m,t,r,weight}]of rows.entries()){let q=Qv[i],g=t.reduce((s,v)=>s*F[v],1n);if(F[M]%g!==0n)throw Error("factorial");let w=BigInt(weight)*F[M]/g,v=BigInt(4*r-18)*q;for(let j of hop.get(m))v-=4n*Qv[lookup(j,t)];for(let h=0;h<8;h++){let s=(m>>h&1)?3n:-3n;if(t[h]){let u=t.slice();u[h]--;v-=s*BigInt(t[h])*Qv[lookup(m,u)]}if(r<M){let u=t.slice();u[h]++;v-=s*Qv[lookup(m,u)]}}
N+=w*q*q;H+=w*q*v;if(r===M)top+=w*q*q;}
let n=tauD*H-4n*tauN*top,d=tauD*4n*N,scale=10n**12n;function ceil(a,b){return a<0n?a/b:(a+b-1n)/b}return {M,rows:rows.length,expanded:b.total,N:String(N),H:String(H),top:String(top),num:String(n),den:String(d),upper12:String(ceil(n*scale,d))};
}


function ap8IntegerProposal(b,steps=700){
 const {M,rows,hop,lookup}=b,N=rows.length,pad=24,nb=new Int32Array(N*pad).fill(-1),w=new Int16Array(N*pad),diag=new Int16Array(N);let x=new Float64Array(N),y=new Float64Array(N);
 for(let [i,{m,t,r}] of rows.entries()){let n=0,off=i*pad,sg=1;diag[i]=64-(4*r-18);
 for(let j of hop.get(m)){nb[off+n]=lookup(j,t);w[off+n++]=4}for(let h=0;h<8;h++){let s=(m>>h&1)?1:-1;if(s<0&&t[h]%2)sg=-sg;
 if(t[h]){let u=t.slice();u[h]--;nb[off+n]=lookup(m,u);w[off+n++]=3*s*t[h]}
 if(r<M){let u=t.slice();u[h]++;nb[off+n]=lookup(m,u);w[off+n++]=3*s}}
 if(n>pad)throw Error("degree");let a=10000000000n*13n**BigInt(r)*BigInt(hop.get(m).length),d=8n*20n**BigInt(r);x[i]=sg*Number((a+d/2n)/d);
 }
 let maxEver=0;
 for(let k=0;k<steps;k++){
   let ma=0;for(let i=0;i<N;i++){let v=diag[i]*x[i],off=i*pad;for(let j=0;j<pad;j++){let k0=nb[off+j];if(k0<0)break;v+=w[off+j]*x[k0]}if(!Number.isSafeInteger(v)||Math.abs(v)>2**50)throw Error("exact integer guard");
   let a=Math.abs(v),p=Math.floor((a+55)/110);y[i]=Math.sign(v)*p;ma=Math.max(ma,p);
   }if(ma>2**41)throw Error("bound");maxEver=Math.max(maxEver,ma);[x,y]=[y,x]
 }
 return {q:Array.from(x,String),maxEver,steps};
}

const S=10n**12n;
function exactTail(L,D=4.5,center=true,R=80){
 let beta=BigInt(2*D),l=BigInt(L)+(center?4500000000000n:0n),K=5250000000000n,d=BigInt(R-5)*S,a=[{r:R,d:String(d)}];
 // at r>=R d_r=(r-5), diag residual-rank difference=5-K-L
 let tail=(5n*S-K-l)*2n*BigInt(R-4)-beta*S*BigInt(R+1);if(tail<0n)throw Error("affine tail");
 for(let r=R-1;r>=5;r--){let num=beta*BigInt(r+1)*S*S,den=2n*d;if(den<=0n)break;let z=BigInt(r)*S-K-l-(num+den-1n)/den;
  a.push({r,d:String(z)});if(z<=0n)break;d=z;
 }
 return {L:String(L),center,beta:String(beta)+"/2",R,tailGuard:String(tail),rows:a};
}
function finiteQFail(L,K=5200000000000n,r0=11,R=30){let E=BigInt(L),d0=1n,d1=BigInt(r0)*S-K-E,a=[{r:r0,D:String(d1)}];for(let r=r0+1;r<=R;r++){let z=(BigInt(r)*S-K-E)*d1-9n*BigInt(r)*S*S*d0;a.push({r,D:String(z)});if(z<=0n)break;d0=d1;d1=z;}return {L:String(L),K:String(K),r0,R,rows:a}}

function sha256Ascii(s){
 const K=[0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2];
 const H=[0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19];
 const z=new Uint8Array(Math.ceil((s.length+9)/64)*64);for(let i=0;i<s.length;i++){let c=s.charCodeAt(i);if(c>127)throw Error('ascii');z[i]=c;}z[s.length]=128;
 let bits=BigInt(s.length)*8n;for(let k=0;k<8;k++)z[z.length-k-1]=Number(bits>>BigInt(8*k)&255n);
 let W=new Uint32Array(64),rr=(x,n)=>(x>>>n)|(x<<(32-n));
 for(let p=0;p<z.length;p+=64){
 for(let i=0;i<16;i++)W[i]=(z[p+4*i]<<24)|(z[p+4*i+1]<<16)|(z[p+4*i+2]<<8)|z[p+4*i+3];
 for(let i=16;i<64;i++){let u=W[i-15],v=W[i-2],s0=rr(u,7)^rr(u,18)^(u>>>3),s1=rr(v,17)^rr(v,19)^(v>>>10);W[i]=(W[i-16]+s0+W[i-7]+s1)>>>0;}
 let [a,b,c,d,e,f,g,h]=H;
 for(let i=0;i<64;i++){let S1=rr(e,6)^rr(e,11)^rr(e,25),ch=(e&f)^(~e&g),T1=(h+S1+ch+K[i]+W[i])>>>0,S0=rr(a,2)^rr(a,13)^rr(a,22),maj=(a&b)^(a&c)^(b&c),T2=(S0+maj)>>>0;h=g;g=f;f=e;e=(d+T1)>>>0;d=c;c=b;b=a;a=(T1+T2)>>>0;}
 for(let [i,v] of [a,b,c,d,e,f,g,h].entries())H[i]=(H[i]+v)>>>0;
 }return H.map(x=>x.toString(16).padStart(8,'0')).join('');
}


function signedGate(b,Q){
const S=10n**12n,target=-11836211873673n,K=5250000000000n,relative=target+4500000000000n,F=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),C=(a,b)=>-F(-a,b),abs=x=>x<0n?-x:x,rows=[];
let next=75n*S,lhs=(5n*S-K-relative)*2n*76n,rhs=9n*81n*S;if(lhs<rhs)throw Error("tail anchor");
for(let r=79;r>=11;r--){let z=(BigInt(r)*S-K-relative)*2n*next-9n*BigInt(r+1)*S*S,d=F(z,2n*next),margin=z-2n*next*d;if(d<=0n||margin<0n)throw Error("tail");rows.push({r,d:String(d),next:String(next),margin:String(margin)});next=d}
const D=next, q=Q.map(BigInt), M=b.M, hist={},counts={zero:0,zeroExpanded:0,negative:0,negativeExpanded:0,top:0,topExpanded:0,topNegative:0,topNegativeExpanded:0,interiorNegative:0,interiorNegativeExpanded:0,transfer:0,transferExpanded:0,diagTransfer:0,diagTransferExpanded:0,phononBad:0,phononGood:0,electronBad:0,electronGood:0,boundaryBad:0,boundaryGood:0};let worst=null,worstRow=null,checks=0;let minByRank={};
for(let [i,{m,t,r,weight}] of b.rows.entries()){let x=q[i],hv=BigInt(4*r-18)*x,sg=j=>(m>>j&1)?1n:-1n,sign=x===0n?0n:x>0n?1n:-1n;
for(let n of b.hop.get(m)){let v=q[b.lookup(n,t)];hv-=4n*v;if(x*v>0n)counts.electronGood+=weight;else if(x*v<0n)counts.electronBad+=weight}
for(let a=0;a<8;a++){let s=sg(a);if(t[a]){let u=t.slice();u[a]--;let v=q[b.lookup(m,u)];hv-=3n*s*BigInt(t[a])*v;if(s*x*v>0n)counts.phononGood+=weight;else if(s*x*v<0n)counts.phononBad+=weight}if(r<M){let u=t.slice();u[a]++;let v=q[b.lookup(m,u)];hv-=3n*s*v;if(s*x*v>0n)counts.phononGood+=weight;else if(s*x*v<0n)counts.phononBad+=weight}}
let top=0n;if(r===M){counts.top++;counts.topExpanded+=weight;for(let a=0;a<8;a++){top+=BigInt(t[a]+1)*x;counts.diagTransfer++;counts.diagTransferExpanded+=weight;if(t[a])for(let d=0;d<8;d++)if(a!==d){let u=t.slice();u[a]--;u[d]++;let v=q[b.lookup(m,u)],s=sg(a)*sg(d);top+=s*BigInt(t[a])*v;counts.transfer++;counts.transferExpanded+=weight;if(s*x*v>0n)counts.boundaryGood+=weight;else if(s*x*v<0n)counts.boundaryBad+=weight}}}
let num=4n*D*hv-9n*S*top,den=16n*D*x,res=x*(num*S-target*den);checks++;
if(x===0n){counts.zero++;counts.zeroExpanded+=weight;hist[r]=hist[r]||{zero:0,negative:0};hist[r].zero++;continue}
if(res<0n){counts.negative++;counts.negativeExpanded+=weight;hist[r]=hist[r]||{zero:0,negative:0};hist[r].negative++;if(r===M){counts.topNegative++;counts.topNegativeExpanded+=weight}else{counts.interiorNegative++;counts.interiorNegativeExpanded+=weight}}
let a=sign*num,d=abs(den),rr=minByRank[r];if(!rr||a*BigInt(rr.d)<BigInt(rr.a)*d)minByRank[r]={a:String(a),d:String(d),i,t,m,rowFloor:String(F(a*S,d))};if(worst===null||a*worst[1]<worst[0]*d){worst=[a,d];worstRow={i,t,m,r,q:String(x),hv:String(hv),top:String(top),rowFloor:String(F(a*S,d)),res:String(res)}}}
return {tail:{anchor:{r:80,d:"75000000000000",lhs:String(lhs),rhs:String(rhs)},D:String(D),rows},target:String(target),counts,hist,checks,minByRank,worstRow}
}
// ap8Build(10), ap8IntegerProposal(b,600); signedGate(b,q)