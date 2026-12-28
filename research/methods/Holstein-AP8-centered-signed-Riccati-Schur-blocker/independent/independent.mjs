/* Independent AP8 centered signed feasibility audit.
 * Alternate full explicit orbit map, integer q replay, virtual-rank11 B†B,
 * exact row and tail diagnostics. This is a scoped blocker, no PSD proof.
 */
const A=(()=>{
function build(M){
const check=(x,m)=>{if(!x)throw Error(m)}, B=M+1,Pow=Array.from({length:8},(_,i)=>B**i),BigKey=B**8,pop=x=>{let k=0;for(;x;x&=x-1)k++;return k},masks=[];
for(let x=0;x<256;x++)if(pop(x)===4)masks.push(x);check(masks.length===70,"mask count");let maskId=new Int16Array(256).fill(-1);masks.forEach((x,i)=>maskId[x]=i);
const T=[],K=[],rank=[],fac=[],keyTo=new Map,F=[1];for(let i=1;i<=M;i++)F.push(F[i-1]*i);
function rec(r,t){if(t.length===7){let u=[...t,r],k=u.reduce((a,x,i)=>a+x*Pow[i],0),rr=u.reduce((a,x)=>a+x,0);keyTo.set(k,T.length);T.push(u);K.push(k);rank.push(rr);fac.push(u.reduce((a,x)=>a*F[x],1));return}for(let a=0;a<=r;a++)rec(r-a,[...t,a])}
for(let r=0;r<=M;r++)rec(r,[]);let nc=T.length,expected=70*nc,counts=M===8?900900:M===10?3063060:null;check(expected===counts,"full tuple count");
let perm=[];for(let shift=0;shift<8;shift++)for(let ref=0;ref<2;ref++)perm.push(Array.from({length:8},(_,i)=>(shift+(ref?-i:i)+8)&7));
let tm=perm.map(p=>Int32Array.from(masks,m=>{let u=0;for(let i=0;i<8;i++)if(m>>i&1)u|=1<<p[i];return maskId[u]})),tt=perm.map(p=>Int32Array.from(T,t=>{let key=0;for(let i=0;i<8;i++)key+=t[i]*Pow[p[i]];let j=keyTo.get(key);check(j!==undefined,"permutation rank");return j}));
let canon=new Int32Array(expected).fill(-1),orbitSize=new Int8Array(expected),orbitCnt=0;
for(let i=0;i<expected;i++){if(canon[i]!==-1)continue;let ti=(i/70)|0,mi=i%70,img=[],best=-1,bestkey=Infinity;for(let h=0;h<16;h++){let t=tt[h][ti],m=tm[h][mi],k=masks[m]*BigKey+K[t],f=t*70+m;check(rank[t]===rank[ti]&&fac[t]===fac[ti],"rank/factorial invariance");if(!img.includes(f))img.push(f);if(k<bestkey){bestkey=k;best=f}}for(let j of img){check(canon[j]===-1,"distinct literal orbits");canon[j]=best}orbitSize[best]=img.length;orbitCnt++}
const rows=[],index=new Int32Array(expected).fill(-1),hops=[],defects=[];
for(let x of masks){let list=[],d0=0,d1=0;
 for(let i=0;i<8;i++){let j=(i+1)&7;if((x>>i&1)===(x>>j&1)){if(x>>i&1)d1++;else d0++;continue}let a=x>>i&1?i:j,b=x>>i&1?j:i;
 // explicit Fock list removal/insertion parity, edge Peierls seam.
 let occupied=[];for(let k=0;k<8;k++)if(x>>k&1)occupied.push(k);let pos=occupied.indexOf(a);check(pos>=0,"ann");occupied.splice(pos,1);let ins=occupied.findIndex(k=>k>b);if(ins<0)ins=occupied.length;occupied.splice(ins,0,b);
 let seam=i===7?-1:1,sg=(pos+ins)%2?-1:1,t=-seam*sg;check(t===-1,"AP8 physical negative hop");let y=occupied.reduce((s,k)=>s|1<<k,0);check(maskId[y]>=0,"sector");list.push(maskId[y]);}
 check(d0===d1,"half-fill defects");hops.push(list);defects.push(d0+d1)}
for(let i=0;i<expected;i++)if(canon[i]===i){index[i]=rows.length;let ti=(i/70)|0,mi=i%70;rows.push({ti,mi,m:masks[mi],t:T[ti],r:rank[ti],weight:orbitSize[i],g:fac[ti]})}
check(rows.length===orbitCnt&&rows.reduce((a,x)=>a+x.weight,0)===expected,"orbit exact count");check(rows.length===(M===8?56880:192624),"author row count");
const nr=rows.length,pad=24,nb=new Int32Array(nr*pad).fill(-1),wi=new Int16Array(nr*pad),wf=new Float64Array(nr*pad),kind=new Int8Array(nr*pad),degree=new Int8Array(nr),ds=new Int16Array(nr),sg=new Int8Array(nr);
let lookup=(mi,ti)=>{check(ti!==undefined,"tuple lookup");let j=index[canon[70*ti+mi]];check(j>=0,"canonical row lookup");return j};
for(let i=0;i<nr;i++){let {m,mi,ti,t,r}=rows[i],off=i*pad,l=0,s=1;ds[i]=4*r-18;
for(let j of hops[mi]){nb[off+l]=lookup(j,ti);wi[off+l]=4;wf[off+l]=1;kind[off+l++]=0}
for(let h=0;h<8;h++){let v=(m>>h&1)?1:-1;if(v<0&&t[h]%2)s=-s;if(t[h]){nb[off+l]=lookup(mi,keyTo.get(K[ti]-Pow[h]));wi[off+l]=3*v*t[h];wf[off+l]=.75*v*Math.sqrt(t[h]);kind[off+l++]=-1}if(r<M){nb[off+l]=lookup(mi,keyTo.get(K[ti]+Pow[h]));wi[off+l]=3*v;wf[off+l]=.75*v*Math.sqrt(t[h]+1);kind[off+l++]=1}}
check(l<=pad,"degree");degree[i]=l;sg[i]=s;
}
let maxRowAbs=0;for(let i=0;i<nr;i++){let z=Math.abs(64-ds[i]);for(let j=0;j<degree[i];j++)z+=Math.abs(wi[i*pad+j]);maxRowAbs=Math.max(maxRowAbs,z)}check(maxRowAbs<=168,"integer iteration guard");
return {M,rows,nr,expected,hops,defects,maskId,maskCount:masks.length,edges:hops.reduce((s,x)=>s+x.length,0)/2,canon,nb,wi,wf,kind,degree,ds,sg,F,pad,maxRowAbs,lookup,keyTo,K,Pow}
}
function iprop(b,steps){let {M,rows,nr,hops,nb,wi,degree,ds,sg,pad}=b,x=new Float64Array(nr),y=new Float64Array(nr),maxEver=0;
for(let i=0;i<nr;i++){let r=rows[i].r,a=10000000000n*13n**BigInt(r)*BigInt(hops[rows[i].mi].length),d=8n*20n**BigInt(r);x[i]=sg[i]*Number((a+d/2n)/d)}
for(let s=0;s<steps;s++){let ma=0;for(let i=0;i<nr;i++){let v=(64-ds[i])*x[i],off=i*pad;for(let l=0;l<degree[i];l++)v+=wi[off+l]*x[nb[off+l]];if(!Number.isSafeInteger(v)||Math.abs(v)>2**50)throw Error("integer iteration guard");let a=Math.abs(v);let p=Math.floor((a+55)/110);y[i]=Math.sign(v)*p;ma=Math.max(ma,p)}if(ma>2**41)throw Error("state bound");maxEver=Math.max(maxEver,ma);[x,y]=[y,x]}
return {q:Array.from(x,String),maxEver,steps};
}
function fprop(b,steps){let {M,rows,nr,hops,nb,wf,degree,ds,sg,pad}=b,x=new Float64Array(nr),y=new Float64Array(nr);
for(let i=0;i<nr;i++){let {r,g,mi}=rows[i];x[i]=sg[i]*.65**r/Math.sqrt(g)*Math.sqrt(hops[mi].length)}
let sh=M+8;
for(let s=0;s<steps;s++){let norm=0;for(let i=0;i<nr;i++){let z=(sh-ds[i]/4)*x[i],off=i*pad;for(let l=0;l<degree[i];l++)z+=wf[off+l]*x[nb[off+l]];y[i]=z;norm=Math.max(norm,Math.abs(z))}for(let i=0;i<nr;i++)y[i]/=norm;[x,y]=[y,x]}
return {q:rows.map((r,i)=>String(BigInt(Math.round(x[i]*Math.sqrt(r.g)*1e10))))}
}
function ray(b,Q){let {M,rows,nr,expected,nb,wi,kind,degree,ds,pad,F}=b,q=Q.map(BigInt),norm=0n,diag=0n,hop=0n,raise=0n,lower=0n,top=0n;let fm=BigInt(F[M]),pcount=0,rcount=0,hcount=0;
for(let i=0;i<nr;i++){let r=rows[i],g=BigInt(r.g);if(fm%g!==0n)throw Error("factorial integral");let w=BigInt(r.weight)*fm/g,qi=q[i],qq=qi*qi;norm+=w*qq;if(r.r===M)top+=w*qq;diag+=BigInt(ds[i])*w*qq;let off=i*pad;
for(let l=0;l<degree[i];l++){let j=nb[off+l],z=-BigInt(wi[off+l])*w*qi*q[j];if(kind[off+l]===0){hop+=z;hcount++}else if(kind[off+l]===1){raise+=z;pcount++}else{lower+=z;rcount++}}
}
if(raise!==lower)throw Error("directed phonon symmetry");let H=diag+hop+2n*raise,d=4n*norm,S=10n**12n,ceil=(a,b)=>a/b+(a>0n&&a%b?1n:0n);
return{M,rows:nr,expanded:expected,N:String(norm),H:String(H),top:String(top),upper12:String(ceil(H*S,d)),parts:[diag,hop,raise,lower].map(String),edges:{representativeHop:hcount,raises:pcount,lowers:rcount},physicalHops:b.edges,maxRowAbs:b.maxRowAbs}
}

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



function independentGate(b,Q){
const S=10n**12n,target=-11836211873673n,K=5250000000000n,l=target+4500000000000n,F=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),C=(n,d)=>-F(-n,d),abs=n=>n<0n?-n:n;
let d=75n*S,rows=[],lhs=2n*(5n*S-K-l)*76n,rhs=9n*81n*S;if(lhs<rhs)throw Error('tail');
for(let r=79;r>=11;r--){let diag=BigInt(r)*S-K-l,p=C(9n*BigInt(r+1)*S*S,2n*d),z=diag-p,margin=(diag-z)*2n*d-9n*BigInt(r+1)*S*S;if(z<=0n||margin<0n)throw Error('Riccati');rows.push({r,d:String(z),next:String(d),margin:String(margin)});d=z}
let D=d,q=Q.map(BigInt),count={zero:0,zeroExpanded:0,negative:0,negativeExpanded:0,top:0,topExpanded:0,topNegative:0,topNegativeExpanded:0,interiorNegative:0,interiorNegativeExpanded:0,transfer:0,transferExpanded:0,diagTransfer:0,diagTransferExpanded:0,phononBad:0,phononGood:0,electronBad:0,electronGood:0,boundaryBad:0,boundaryGood:0},hist={},minByRank={},worst=null,worstRow=null;
const {rows:physical,nr,nb,wi,kind,degree,ds,pad,lookup,keyTo,K:keys,Pow}=b;
for(let i=0;i<nr;i++){let {m,mi,ti,t,r,weight}=physical[i],x=q[i],hv=BigInt(ds[i])*x,off=i*pad;for(let z=0;z<degree[i];z++){let j=nb[off+z],w=BigInt(wi[off+z]),v=q[j];hv-=w*v;let s=w*x*v;if(kind[off+z]===0){if(s>0n)count.electronGood+=weight;else if(s<0n)count.electronBad+=weight}else{if(s>0n)count.phononGood+=weight;else if(s<0n)count.phononBad+=weight}}
let top=0n;
if(r===10){count.top++;count.topExpanded+=weight; // Compose raising and lowering through virtual rank11.
for(let j=0;j<8;j++){let sj=m>>j&1?1n:-1n;for(let a=0;a<8;a++){let n=t[a]+(a===j?1:0);if(n===0)continue;let sa=m>>a&1?1n:-1n,k=keyTo.get(keys[ti]+Pow[j]-Pow[a]),v=q[lookup(mi,k)];top+=sj*sa*BigInt(n)*v;if(a===j){count.diagTransfer++;count.diagTransferExpanded+=weight}else{count.transfer++;count.transferExpanded+=weight;let z=sj*sa*x*v;if(z>0n)count.boundaryGood+=weight;else if(z<0n)count.boundaryBad+=weight}}}}
let num=4n*D*hv-9n*S*top,den=16n*D*x,res=x*(num*S-target*den);if(x===0n){count.zero++;count.zeroExpanded+=weight;hist[r]=hist[r]||{zero:0,negative:0};hist[r].zero++;continue}
let a=x>0n?num:-num,dd=abs(den);if(a*S<target*dd){if(res>=0n)throw Error('sign disagreement');count.negative++;count.negativeExpanded+=weight;hist[r]=hist[r]||{zero:0,negative:0};hist[r].negative++;if(r===10){count.topNegative++;count.topNegativeExpanded+=weight}else{count.interiorNegative++;count.interiorNegativeExpanded+=weight}}
let old=minByRank[r];if(!old||a*BigInt(old.d)<BigInt(old.a)*dd)minByRank[r]={a:String(a),d:String(dd),i,t,m,rowFloor:String(F(a*S,dd))};if(!worst||a*worst[1]<worst[0]*dd){worst=[a,dd];worstRow={i,t,m,r,q:String(x),hv:String(hv),top:String(top),rowFloor:String(F(a*S,dd)),res:String(res)}}
}
let lowerDiag=10n*S-4500000000000n-K-target,pen=C(99n*S*S,2n*D),topFloor=lowerDiag-pen,topCeil=10n*S-4500000000000n+K-target;if(topFloor<=0n||topCeil>23n*S)throw Error('top block')
let m=15,n=23,mi=b.maskId[m],ni=b.maskId[n];if(!b.hops[mi].includes(ni)||!b.hops[ni].includes(mi)||!(m>>3&1)||(n>>3&1))throw Error('cycle');let witness=-859n,denw=70n;if(witness*S>=-11985562034400n*denw||witness*S>=target*denw)throw Error('comparison');
return{tail:{anchor:{r:80,d:'75000000000000',lhs:String(lhs),rhs:String(rhs)},D:String(D),rows},target:String(target),counts:count,hist,checks:nr,minByRank,worstRow,topBlock:{lower12:String(topFloor),rawUpper12:String(topCeil),upper:'23'},cycle:{mask:m,next:n,site:3,signs:[-1,-1,1,-1],product:-1},absoluteComparison:{energy:'-859/70',electronicEdges:b.edges}}
}
return {build,iprop,ray,sha256Ascii,independentGate};})();
if(A.sha256Ascii('abc')!=='ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad')throw Error('sha');
const b=A.build(10),a=A.iprop(b,600),sha=A.sha256Ascii(JSON.stringify(a.q));
console.log(JSON.stringify({sha,maxEver:a.maxEver,physical:A.ray(b,a.q),...A.independentGate(b,a.q)},null,2));
