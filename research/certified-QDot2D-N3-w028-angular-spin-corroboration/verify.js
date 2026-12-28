
function exactSpinAngular(aRaw,q){
const S=10n**110n,T=10n**15n,abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a||1n},R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error('zero denominator');let g=gcd(a,b);return[a/g,b/g]},Radd=(a,b)=>R(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),Rmul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),Rdiv=(a,b)=>R(a[0]*b[1],a[1]*b[0]),Rpow=(a,n)=>R(a[0]**BigInt(n),a[1]**BigInt(n)),fl=(a,b)=>a/b-(a<0n&&a%b?1n:0n),ce=(a,b)=>-fl(-a,b),I=a=>[fl(a[0]*S,a[1]),ce(a[0]*S,a[1])],Z=I(R(0)),one=I(R(1)),A=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>A(a,neg(b)),min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b,M=(a,b)=>{let z=a.flatMap(x=>b.map(y=>x*y));return[fl(z.reduce(min),S),ce(z.reduce(max),S)]},D=(a,b)=>{if(b[0]<=0n)throw Error('positive division');let z=a.flatMap(x=>b.map(y=>fl(x*S,y))),h=a.flatMap(x=>b.map(y=>ce(x*S,y)));return[z.reduce(min),h.reduce(max)]},sc=(a,k)=>k>=0n?[a[0]*k,a[1]*k]:[a[1]*k,a[0]*k],root=n=>{if(n<0n)throw Error('sqrt');if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}},sqrt=a=>{let l=root(a[0]*S),h=root(a[1]*S);return[l,h*h===a[1]*S?h:h+1n]},str=x=>x.map(String),ticks=x=>[String(fl(x[0]*T,S)),String(ce(x[1]*T,S))],parse=x=>{let [a,b='']=String(x).split('.');return R(a+b,10n**BigInt(b.length))};
function atan(n){let s=Z;for(let j=0;j<160;j++)s=A(s,I(R(j%2?-1:1,BigInt(2*j+1)*BigInt(n)**BigInt(2*j+1))));return[s[0],s[1]+I(R(1,321n*BigInt(n)**321n))[1]]}const pi=sub(sc(atan(5),16n),sc(atan(239),4n));
const w=I(R(7,25)),lam0=D(sqrt(I(R(18))),sqrt(w)),tt=R(4),a=aRaw.map(parse);let cache=new Map;
function mom(s,k){let key=s.join()+':'+k;if(cache.has(key))return cache.get(key);let v;if(k===0)v=I(Rdiv(R(1,2),s));else if(k===1)v=D(sqrt(D(pi,I(s))),sc(I(s),4n));else v=M(mom(s,k-2),I(Rdiv(R(k,2),s)));cache.set(key,v);return v}
function trial(lam,constant){let N=Z,H=Z,H2=Z,m=4;let action=x=>[[m-1,lam],[m,I(Rmul(R(4*(m+1)),x))],[m+2,sub(I(R(1,4)),I(Rmul(R(4),Rpow(x,2))))]];for(let j=0;j<a.length;j++)for(let k=0;k<a.length;k++){let s=Radd(a[j],a[k]),qq=BigInt(q[j])*BigInt(q[k]),Aq=action(a[j]),Bq=action(a[k]),h=Z,hh=Z;for(let [l,c]of Bq)h=A(h,M(c,mom(s,m+l)));for(let [l,c]of Aq)for(let [r,d]of Bq)hh=A(hh,M(M(c,d),mom(s,l+r)));N=A(N,sc(mom(s,2*m),qq));H=A(H,sc(h,qq));H2=A(H2,sc(hh,qq))}
if(N[0]<=0n)throw Error('positive norm');let mean=D(H,N),variance=sub(D(H2,N),M(mean,mean));if(variance[1]<0n)throw Error('variance');let c=sub(I(R(1,4)),M(lam,I(Rdiv(R(1,2),Rpow(tt,3)))));if(c[0]<=0n)throw Error('tangent c');let pole=A(sc(sqrt(c),14n),M(lam,I(Rdiv(R(3,2),tt)))),gap=pole[0]-mean[1];if(gap<=0n)throw Error('Temple pole');let lower=mean[0]-ce(variance[1]*S,gap),phys=M(w,sub(A(one,[lower,lower]),constant));return{norm:str(N),H:str(H),H2:str(H2),mean:ticks(mean),variance:ticks(variance),tangentC:str(c),pole:ticks(pole),gap:String(fl(gap*T,S)),temple:String(fl(lower*T,S)),physLower:String(fl(phys[0]*T,S)),rawPhysical:str(phys)}}
let result=trial(lam0,Z);return{lambda0:str(lam0),result}
}

function checkK1Sign(){
const I=[[4,0],[0,4]],a=[[-4,0],[0,4]],b=[[2,4],[3,-2]],mm=(U,V)=>U.map((r,i)=>r.map((_,j)=>{let n=U[i][0]*V[0][j]+U[i][1]*V[1][j];if(n%4)throw Error('matrix scale');return n/4})),eq=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
if(!eq(mm(a,a),I)||!eq(mm(b,b),I)||!eq(mm(mm(mm(a,b),mm(a,b)),mm(a,b)),I))throw Error('S3 relations');
let rows=[{m:I,s:1,name:'e'},{m:a,s:-1,name:'12'},{m:b,s:-1,name:'23'},{m:mm(a,b),s:1,name:'12*23'},{m:mm(b,a),s:1,name:'23*12'},{m:mm(mm(a,b),a),s:-1,name:'12*23*12'}];if(new Set(rows.map(r=>JSON.stringify(r.m))).size!==6)throw Error('group size');
let sum=[[0,0],[0,0]];for(let r of rows){for(let i=0;i<2;i++)for(let j=0;j<2;j++)sum[i][j]+=r.s*r.m[i][j]}
if(sum.some(r=>r.some(Boolean)))throw Error('nonzero sign projector');
return {coordinate:'(X,Y) with Y=(sqrt(3)/2) Z',matrixScale:4,rows,signProjectorNumerator:sum,K1Dimension:4,signMultiplicity:0};
}

if(typeof require==='function'){let fs=require('fs'),x=JSON.parse(fs.readFileSync(process.argv[2],'utf8'));console.log(JSON.stringify({radial:exactSpinAngular(x.a,x.q),symmetry:checkK1Sign()},null,2))}
