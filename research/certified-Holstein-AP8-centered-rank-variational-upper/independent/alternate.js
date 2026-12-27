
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
return {M,rows,nr,expected,hops,defects,maskId,maskCount:masks.length,edges:hops.reduce((s,x)=>s+x.length,0)/2,canon,nb,wi,wf,kind,degree,ds,sg,F,pad,maxRowAbs}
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


function tailAudit(){
const S=10n**12n,F=(n,d)=>n/d-(n<0n&&n%d?1n:0n),C=(n,d)=>-F(-n,d),ck=(a,m)=>{if(!a)throw Error(m)};
// 707/500 < sqrt2 < 283/200, exact squared inequalities.
ck(707n**2n<2n*500n**2n&&283n**2n>2n*200n**2n,"sqrt2 bounds");
ck(26n**2n*500n<25n*(16n*500n+8n*707n)&&21n**2n*200n>16n*(16n*200n+8n*283n),"kinetic bounds");
let tails=[];for(let L of [-11985562034400n,-11885562034400n,-11420000000000n,-11380000000000n]){
let l=L+4500000000000n,K=5250000000000n;
let R=80,guard=2n*(5n*S-K-l)*76n-9n*81n*S;ck(guard>=0n,"tail guard at 80");
let dNext=75n*S,rows=[{r:80,d:String(dNext)}];for(let r=79;r>=5;r--){let diagonal=BigInt(r)*S-K-l,pen=C(9n*BigInt(r+1)*S*S,2n*dNext),d=diagonal-pen;rows.push({r,d:String(d)});if(d<=0n)break;
ck(2n*(diagonal-d)*dNext>=9n*BigInt(r+1)*S*S,"local directed Young");
dNext=d}
let d11=rows.find(x=>x.r===11),d10=rows.find(x=>x.r===10),d9=rows.find(x=>x.r===9);ck(d11&&BigInt(d11.d)>0n,"M10 centered exterior");
let tau=C(9n*11n*S*S,2n*BigInt(d11.d));tails.push({L:String(L),guard:String(guard),rows,d11,d10,d9,M10TopShift12:String(tau)});
}
let L=-11985562034400n,K=5200000000000n;
let p=1n,d=(11n*S-K-L),D=[{r:11,v:String(d)}];for(let r=12;r<=17;r++){let x=(BigInt(r)*S-K-L)*d-9n*BigInt(r)*S*S*p;D.push({r,v:String(x)});p=d;d=x;}
// first six positive and seventh negative
ck(D.slice(0,6).every(x=>BigInt(x.v)>0n)&&BigInt(D[6].v)<0n,"uncentered scalar non-PSD");
return {tails,uncentered:{L:String(L),K:String(K),leading:D}}
}
function physical(input){
const {x,data}=input,ck=(a,m)=>{if(!a)throw Error(m)},S=10n**12n,L=8,N=4,F=(n,d)=>n/d-(n<0n&&n%d?1n:0n),C=(n,d)=>-F(-n,d),min=a=>a.reduce((x,y)=>x<y?x:y);
const pop=m=>Array.from({length:8},(_,i)=>(m>>i)&1).reduce((a,x)=>a+x,0),masks=Array.from({length:256},(_,i)=>i).filter(m=>pop(m)===4),idx=new Map(masks.map((v,i)=>[v,i])),A=[],def=[],edges=[];
for(let [i,m]of masks.entries()){
let rr=[],d0=0,d1=0;for(let h=0;h<8;h++){let j=(h+1)&7,u=(m>>h)&1,v=(m>>j)&1;if(u===v){if(u)d1++;else d0++;continue}let a=u?h:j,b=u?j:h,ls=[];for(let k=0;k<8;k++)if(m>>k&1)ls.push(k);let p=ls.indexOf(a);ls.splice(p,1);let q=ls.findIndex(k=>k>b);if(q<0)q=ls.length;ls.splice(q,0,b);let sign=-(h===7?-1:1)*((p+q)%2?-1:1);ck(sign===-1,"AP hop");let jdx=idx.get(ls.reduce((s,k)=>s|1<<k,0));rr.push(jdx);if(i<jdx)edges.push([i,jdx,h])}
ck(d0===d1,"half fill");def.push(d0+d1);A.push(rr)
}
let ideal=def.map((d,i)=>d===0?i:-1).filter(i=>i>=0),images=ideal.flatMap(i=>A[i]);ck(ideal.length===2&&new Set(images).size===16&&images.every(j=>def[j]===2),"ideal graph");
let get=ref=>data[ref.sha].map(BigInt),dq=get(x.donorQ[0]),delta=get(x.delta[0]),base=min(dq.map((v,i)=>-C(S*A[i].reduce((s,j)=>s+dq[j],0n),v))),V=dq.map(()=>0n);ck(edges.length===160&&delta.length===160,"edge census");for(let [e,[i,j]]of edges.entries()){V[i]+=F(100n*delta[e]*dq[j],dq[i]);V[j]+=F(100n*delta[e]*dq[i],dq[j])}
let floors=[];for(let r of x.rows){let q=get(r.q[0]),lam=BigInt(r.lam),a=BigInt(r.alpha),local=q.map((v,i)=>{let g=r.event==="mean"?lam*S*BigInt(def[i]):def[i]<=(r.event==="perfect"?0:2)?-lam*S:0n;return g+F(a*V[i],2n)-C((8n-3n*a)*S*A[i].reduce((t,j)=>t+q[j],0n),8n*v)});let h=-9n*S+F(3n*a*base,8n)+min(local);floors.push({event:r.event,alpha:r.alpha,lam:r.lam,h:String(h),minLocal:String(min(local))})}
ck(floors[0].h==="-18103194897058"&&floors[1].h==="-10044063029120"&&floors[2].h==="-19663594574781","prior floor replay");
let results=[];for(let U of [-11121378795152n,-11388161391480n,-11388161391493n]){
let p=C(U-BigInt(floors[0].h),8n),D=F(BigInt(floors[1].h)-U,4n),fromP=2n*(S-p);if(fromP>D)D=fromP;
let pairCount=F(D,2n),occupiedBondFraction=F(D,16n),near=C(U-BigInt(floors[2].h),8n);
let Lb=-11985562034400n,shift=-9n*S,gate=t=>{let z=shift*t+Lb*(S-t)-U*S;return z>0n&&z*z>32n*t*(S-t)*S*S};let lo=S/2n,hi=S;ck(!gate(lo)&&gate(hi),"block endpoints");while(hi-lo>1n){let mid=(lo+hi)/2n;if(gate(mid))hi=mid;else lo=mid}ck(!gate(hi-1n)&&gate(hi),"last failing grid");
results.push({U:String(U),p:String(p),D:String(D),pairCount:String(pairCount),occupiedBondFraction:String(occupiedBondFraction),near:String(near),blockPstrict:String(hi)})
}
return {states:masks.length,edges:edges.length,base:String(base),floors,results}
}
const fs=require('fs'),input=JSON.parse(fs.readFileSync(process.argv[2],'utf8')),expected=JSON.parse(fs.readFileSync(process.argv[3],'utf8'));
if(sha256Ascii('abc')!=='ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad')throw Error('SHA standard abc');
let out=[];
for(let M of [8,10]){let b=build(M);for(let type of M===8?['integer','float']:['integer']){let a=type==='integer'?iprop(b,600):fprop(b,450),hash=sha256Ascii(JSON.stringify(a.q)),e=ray(b,a.q);let row={type,hash,...e,...(a.maxEver===undefined?{}:{maxEver:a.maxEver})};out.push(row);}}
let result={upper:out,tail:tailAudit(),physical:physical(input.tangent)};
if(JSON.stringify(result)!==JSON.stringify(expected))throw Error('exact replay mismatch');console.log(JSON.stringify(result,null,2));
