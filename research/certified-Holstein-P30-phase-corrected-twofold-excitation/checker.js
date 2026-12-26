
function prep(qs,M=2456){
 if(qs.length!==6000||!qs.every(x=>typeof x==='string'&&/^[1-9][0-9]*$/.test(x)))throw Error("chunk");const N=6000,B=(1n<<150n)-1n,L=x=>(x>>5n)|((x&31n)<<145n),R=x=>((x<<5n)&B)|(x>>145n),all=[0n],ix=new Map([[0n,0]]);let cursor=0;
 while(all.length<N){let x=all[cursor++],a=[L(x),R(x),x+1n];if(x&31n)a.push(x-1n);for(let y of a){if(!ix.has(y)){ix.set(y,all.length);all.push(y)}if(all.length===N)break}}
 const f=[1n];for(let i=1;i<=18;i++)f.push(f.at(-1)*BigInt(i));const W=x=>{let w=1n;while(x){w*=f[Number(x&31n)];x>>=5n}return f[18]/w};
 let q=qs.map(BigInt),edges=[],G=994987437107n,D=10n**12n,Z=19917828612819310028573430960272843405899388753350656n;
 for(let i=0;i<M;i++){let x=all[i];for(let y of [L(x),R(x),x+1n,...(x&31n?[x-1n]:[])])if(!ix.has(y))throw Error("unseen neighbor")}
 // directed forward R term for all edges touching support; source raise once.
 for(let i=0;i<N;i++){let x=all[i],j=ix.get(R(x));if(j!==undefined&&(i<M||j<M)&&j!==i){if(W(x)!==W(R(x)))throw Error("translation factorial");edges.push({i,j,a:1,w:W(x)*q[i]*q[j]*D});}
 j=ix.get(x+1n);if(j!==undefined&&(i<M||j<M))edges.push({i,j,a:0,w:W(x)*q[i]*q[j]*G});}
 return {all,edges,M,Z,D};
}
function propose(p){
 let f=new Float64Array(p.M),adj=Array.from({length:p.M},()=>[]),den=new Float64Array(p.M);
 for(let {i,j,a,w} of p.edges){let x=Number(w)/Number(p.Z*p.D);if(i<p.M){adj[i].push([j,a,x]);den[i]+=x}if(j<p.M){adj[j].push([i,-a,x]);den[j]+=x}}
 // Solve minimization Σ w(a + h_j - h_i)^2, optimum h_i = weighted(a+h_j).
 for(let t=0;t<250;t++)for(let i=0;i<p.M;i++){let s=0;for(let [j,a,w] of adj[i])s+=w*(a+(j<p.M?f[j]:0));f[i]=s/den[i]}
 let k=2*Math.PI/30,d=0,quad=0;
 for(let {i,j,a,w} of p.edges){let b=a+(j<p.M?f[j]:0)-(i<p.M?f[i]:0),x=Number(w)/Number(p.Z*p.D);d+=-2*x*(Math.cos(k*b)-Math.cos(k*a));quad+=x*k*k*(b*b-a*a)}
 return {f:Array.from(f),d,quad,range:[Math.min(...f),Math.max(...f)]}
}

function certify(qs,phi,requireGate=true){
 let p=prep(qs,phi.length),M=phi.length;
 const assert=(x,m)=>{if(!x)throw Error(m)},D=10n**12n,S=10n**15n,B=10n**11n,kLo=20943951023n,kHi=20943951024n,err=10000n;
 assert(phi.every(x=>Number.isSafeInteger(x)),"phase pin");let f=phi.map(BigInt);
 const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b);
 const fact=[1n];for(let k=1;k<=10;k++)fact.push(fact.at(-1)*BigInt(k));
 const poly=(a,m)=>{let n=0n;for(let j=0;j<=m;j++)n+=(j%2?-1n:1n)*a**BigInt(2*j)*B**BigInt(2*(m-j))*(fact[2*m]/fact[2*j]);return [n,B**BigInt(2*m)*fact[2*m]]};
 // Exact Machin bounds via alternating rational atan (both directions).
 const add=(u,v)=>[u[0]*v[1]+v[0]*u[1],u[1]*v[1]],sub=(u,v)=>add(u,[-v[0],v[1]]),scale=(u,n)=>[u[0]*n,u[1]],cmp=(u,v)=>u[0]*v[1]-v[0]*u[1];
 const atan=(n,m)=>{let x=[0n,1n];for(let j=0;j<m;j++)x=add(x,[j%2?-1n:1n,BigInt(2*j+1)*n**BigInt(2*j+1)]);return x};
 let piL=sub(scale(atan(5n,10),16n),scale(atan(239n,11),4n)),piU=sub(scale(atan(5n,11),16n),scale(atan(239n,10),4n));
 assert(cmp(piL,[15n*kLo,B])>0n&&cmp(piU,[15n*kHi,B])<0n,"pi directed");
 function cos(a,phase){let x=a<0n?-a:a;assert(x<=2n*B,"cos radius");let [u,ud]=poly(x,4),[l,ld]=poly(x,5);return [floor(l*S,ld)-(phase?err:0n),ceil(u*S,ud)+(phase?err:0n)]}
 const radians=i=>i<M?f[i]*10n**8n:0n;let upper=0n,lower=0n,maxAngle=0n,hop=0,source=0;
 for(let e of p.edges){let {i,j,a,w}=e,base=BigInt(a)*kHi,newA=base+radians(j)-radians(i),v=newA<0n?-newA:newA;maxAngle=maxAngle>v?maxAngle:v;
 let [l0,u0]=cos(base,a===1),[l1,u1]=cos(newA,a===1);upper+=2n*w*(u0-l1);lower+=2n*w*(l0-u1);if(a)hop++;else source++;
 }
 let den=p.Z*D*S,deltaUp=ceil(upper*10n**12n,den),deltaLo=floor(lower*10n**12n,den);
 // old independent gap upper .033437077665696713875 < .033437077666 (directed 1e-12)
 let gapUp=33437077666n+deltaUp;if(requireGate)assert(gapUp<28000000000n,"exclusion gate");
 // m2 coefficient >= .17 via rational x=.41887 < 2k. cosine Taylor lower x²−x⁴/12.
 const xx=41887n,xb=100000n,num=12n*xx*xx*xb*xb-xx**4n,dd=12n*xb**4n;
 assert(2n*kLo*xb>xx*B&&100n*num>17n*dd,"m2 c lower");
 // shifted rank-two lower using 1e-5 scaling: Δ=.15727,c=.17,p=.32, s=.028.
 const d=15727n,c=17000n,s=2800n,pp=32n,scale2=100000n;
 const tr=d+c-2n*s,det=d*c*pp-100n*s*(d+c)+100n*s*s;
 assert(tr>0n&&det>0n&&d>s,"m2 rank two");
 let E0U=-2777270256437n,secondPole=-2620000000000n; if(requireGate)assert(E0U+gapUp<secondPole,"sector simple below pole");return {sectorTrialUpper1e12:String(E0U+gapUp),sectorPole1e12:String(secondPole),M,phaseMilliradians:phi,edges:p.edges.length,hop,source,maxAngleNumerator:String(maxAngle),angleDenominator:String(B),deltaNumerator:[String(lower),String(upper)],deltaDenominator:String(den),deltaInterval1e12:[String(deltaLo),String(deltaUp)],gapUpper1e12:String(gapUp),m2AngleLower:[String(xx),String(xb)],m2cLower:["17","100"],m2TraceShift:[String(tr),String(scale2)],m2DetShift:[String(det),String(100n*scale2*scale2)],m2Threshold:["28","1000"]};
}

const fs=require('fs'),crypto=require('crypto');
function fetch(path,sha){let b=fs.readFileSync(path);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==sha)throw Error("Git SHA");return JSON.parse(b)}
if(process.argv.length!==4)throw Error("usage node checker.js gen17-first.json phase.json");
let raw=fetch(process.argv[2],"0e7dec20e66adbe8147b449f4c6a528881825569"),phi=JSON.parse(fs.readFileSync(process.argv[3],"utf8"));console.log(JSON.stringify(certify(raw,phi),null,2));
