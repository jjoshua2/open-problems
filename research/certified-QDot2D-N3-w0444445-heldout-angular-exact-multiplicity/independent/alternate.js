function alt(input){
const S=10n**125n,T=10n**15n,f=(a,b)=>a/b-(a<0n&&a%b?1n:0n),c=(a,b)=>-f(-a,b),I=(a,b=1n)=>[f(BigInt(a)*S,BigInt(b)),c(BigInt(a)*S,BigInt(b))],A=(x,y)=>[x[0]+y[0],x[1]+y[1]],sub=(x,y)=>[x[0]-y[1],x[1]-y[0]],z=I(0),sort=v=>v.sort((a,b)=>a<b?-1:a>b?1:0),M=(x,y)=>{let v=sort(x.flatMap(a=>y.map(b=>a*b)));return[f(v[0],S),c(v[3],S)]},sc=(x,a)=>a>=0n?[a*x[0],a*x[1]]:[a*x[1],a*x[0]],D=(x,y)=>{if(y[0]<=0n)throw Error("div");return[sort(x.flatMap(a=>y.map(b=>f(a*S,b))))[0],sort(x.flatMap(a=>y.map(b=>c(a*S,b))))[3]]},root=a=>{if(a<0n)throw Error("root");let l=0n,h=1n<<BigInt(Math.ceil(a.toString(2).length/2)+1);while(h-l>1n){let m=(l+h)>>1n;if(m*m<=a)l=m;else h=m}return l},rt=x=>{let l=root(x[0]*S),h=root(x[1]*S);return[l,h*h===x[1]*S?h:h+1n]},fac=n=>{let a=1n;while(n>0)a*=BigInt(n--);return a},tick=x=>[String(f(x[0]*T,S)),String(c(x[1]*T,S))],str=x=>x.map(String);
function atan(k){let a=z;for(let j=0;j<201;j++)a=A(a,I(j%2?-1:1,BigInt(2*j+1)*BigInt(k)**BigInt(2*j+1)));return[a[0]-I(1,403n*BigInt(k)**403n)[1],a[1]]}
let pi=sub(sc(atan(5),16n),sc(atan(239),4n)),w=I(88889,200000),lam0=rt(I(3600000,88889)),p=rt(I(64980,88889)),C=I(64980n*131n,88889n*11200n),lam=A(lam0,M(p,I(3,5))),B=512n,a=input.a.map(x=>BigInt(x*Number(B))),q=input.q.map(BigInt),cache=new Map;
function moment(b,k){let key=b+','+k;if(cache.has(key))return cache.get(key);let out;if(k%2===0){let n=k/2;out=I(fac(n)*B**BigInt(n+1),2n*b**BigInt(n+1))}else{let n=(k+1)/2;out=M(rt(M(pi,I(B,b))),I(fac(2*n)*B**BigInt(n),2n*4n**BigInt(n)*fac(n)*b**BigInt(n)))}cache.set(key,out);return out}
function calc(lambda,constant){let N=z,H=z,H2=z,HA=z,pairs=0;for(let i=0;i<a.length;i++)for(let j=0;j<=i;j++){let b=a[i]+a[j],qq=q[i]*q[j]*(i===j?1n:2n),m=k=>moment(b,k);pairs+=i===j?1:2;let h=A(A(sc(m(4),18n),M(I(-6n*b,B),m(6))),A(M(I(4n*a[i]*a[j]+B*B/4n,B*B),m(8)),M(lambda,m(5))));let ai=I(a[i],B),aj=I(a[j],B),ci=I(B*B/4n-4n*a[i]*a[i],B*B),cj=I(B*B/4n-4n*a[j]*a[j],B*B);
let hi=A(A(M(lambda,m(5)),M(sc(ai,16n),m(6))),M(ci,m(8))),hj=A(A(M(lambda,m(5)),M(sc(aj,16n),m(6))),M(cj,m(8))),hact=M(A(hi,hj),I(1,2));
let h2=A(A(M(M(lambda,lambda),m(4)),M(M(lambda,sc(A(ai,aj),16n)),m(5))),A(A(M(sc(M(ai,aj),256n),m(6)),M(M(lambda,A(ci,cj)),m(7))),A(M(sc(A(M(ai,cj),M(aj,ci)),16n),m(8)),M(M(ci,cj),m(10)))));
N=A(N,sc(m(6),qq));H=A(H,sc(h,qq));HA=A(HA,sc(hact,qq));H2=A(H2,sc(h2,qq));}
if(H[0]>HA[1]||HA[0]>H[1])throw Error("H mismatch");let mean=D(H,N),v=sub(D(H2,N),M(mean,mean)),ct=sub(I(1,4),M(lambda,I(40n**3n,2n*149n**3n))),pole=A(sc(rt(ct),12n),M(lambda,I(60,149))),gap=pole[0]-mean[1],lower=mean[0]-c(v[1]*S,gap),phys=M(w,sub(A(I(1),[lower,lower]),constant));return{pairs,N:str(N),H:str(H),Haction:str(HA),H2:str(H2),mean:tick(mean),variance:tick(v),pole:tick(pole),gap:String(f(gap*T,S)),temple:String(f(lower*T,S)),physLower:String(f(phys[0]*T,S)),rawPhysical:str(phys)}}
return{control:calc(lam0,z),even:calc(A(lam0,M(p,I(4,5))),I(64980n*9n,88889n*700n)),odd:calc(A(lam0,M(p,I(2,5))),I(64980n*19n,88889n*2800n)),L2:calc(lam,C)}}

function independent(){
const S=10n**135n,T=10n**15n;
const root=n=>{let l=0n,h=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(h-l>1n){let m=(h+l)>>1n;if(m*m<=n)l=m;else h=m}return l};
const floor=(a,b)=>a/b,ceil=(a,b)=>(a+b-1n)/b;
let lo=root(floor(3600000n*S*S,88889n)),hi=lo+1n;if(!(88889n*lo*lo<=3600000n*S*S&&88889n*hi*hi>3600000n*S*S))throw Error("lambda");
let c0=floor(32n*S-hi,128n),c1=ceil(32n*S-lo,128n);if(c0<=0n)throw Error("c");
let rt0=root(c0*S),rt1=root(c1*S)+1n;
let off0=floor(3n*lo,8n),off1=ceil(3n*hi,8n);
let pole0=10n*rt0+off0,pole1=10n*rt1+off1;
let p0=floor(88889n*(S+pole0),200000n),p1=ceil(88889n*(S+pole1),200000n);
let ticks=(a,b)=>[String(floor(a*T,S)),String(ceil(b*T,S))],str=(a,b)=>[String(a),String(b)];
return {scale:String(S),lambda:str(lo,hi),c:str(c0,c1),offset:str(off0,off1),pole2:str(pole0,pole1),physical:str(p0,p1),poleTicks:ticks(pole0,pole1),physicalTicks:ticks(p0,p1)};
}

if(typeof require==='function'){let fs=require('fs');console.log(JSON.stringify({radial:alt(JSON.parse(fs.readFileSync(process.argv[2],'utf8'))),count:independent()},null,2))}
