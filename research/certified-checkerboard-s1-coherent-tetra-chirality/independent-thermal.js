function thermal(R){
const A=(v)=>{if(!v)throw Error("arithmetic mismatch")},Q=10n**40n,ceil=(n,d)=>n/d+(n%d>0n?1n:0n),floor=(n,d)=>n/d-(n%d<0n?1n:0n);
function expneg(n,d){let t=Q,S=Q;for(let k=1n;k<=100n;k++){t=floor(t*n,d*k);S+=t}return ceil(Q*Q,S)}
function logup(x){let k=0n;while(x>=2n*Q){x=ceil(x,2n);k++}function L(z){let p=z,s=0n,zz=ceil(z*z,Q);for(let j=0n;j<60n;j++){s+=ceil(p,2n*j+1n);p=ceil(p*zz,Q)}return 2n*(s+ceil(p*Q,121n*(Q-zz)))}return L(ceil((x-Q)*Q,x+Q))+k*L(ceil(Q,3n))}
let a6=[];for(let z of [0,2,4,6,8]){let Z=3n*Q;for(let [delta,r0,r1] of [[1,6,12],[3,10,20],[6,7,14],[10,9,0]]){Z+=BigInt(r0)*expneg(3n*BigInt(delta),4n)+BigInt(r1)*expneg(3n*BigInt(delta)+4n*BigInt(z),4n)}let a=ceil(3n*Q+logup(Z),4n);a6.push(ceil(a*1000000n,Q));}A(a6.every((x,i)=>x===BigInt(R.thermal.params[i].a6)));A(logup(3n*Q)<11n*Q/10n);
let U=-1526695408n,checks=0;for(let r of R.arithmetic.macro){A(BigInt(r.cap9)===U-1000n*BigInt(r.l));checks++}for(let r of R.arithmetic.locals){A(BigInt(r.floor12)===floor((1000n*BigInt(r.l)-U)*1000n,BigInt(r.a)));checks++}
for(let r of R.thermal.rows){let t=BigInt(r.T_1e4),f=80000n-3n*t,nu=U+110000n*t,n=(10n*U+a6[0]*t)*8000n,d=f;if(n>nu*d){n=nu;d=1n}A(ceil(n*1000n,d)===BigInt(r.eU12));checks++;
let lo=(l,a,n,d)=>{let v=floor((BigInt(l)*1000n*d-n)*1000n,BigInt(a)*d);return v>0n?v:0n};
let p=lo(-1514040,300,n,d),v=lo(-1513730,44,n,d);A(p===BigInt(r.pUncond12)&&v===BigInt(r.rUncond12)&&lo(-1514040,300,nu,1n)===BigInt(r.pNaive12)&&lo(-1513730,44,nu,1n)===BigInt(r.rNaive12));checks+=4;
for(let [i,c] of r.macro.entries()){let j=R.arithmetic.macro[i],b=ceil(n-1000n*BigInt(j.l)*d,d),g=1000n*BigInt(j.geometry);A(BigInt(c.cap9)===(b<g?b:g));checks++;}
for(let [i,c] of r.conditional.entries()){let z=BigInt(c.z),nr=f*(-1513730000n)-8000n*t*a6[i]-U*80000n,dr=44n*f+2n*t*z,rr=floor(nr*1000n,dr);rr=rr>0n?rr:0n;let np=f*(-1514040000n)-8000n*t*a6[i]-U*80000n,dp=9n*300n*f+200n*t*z,pp=floor(np*9000n,dp);pp=pp>0n?pp:0n;A(rr===BigInt(c.r12)&&pp===BigInt(c.p12));checks+=2;if(rr>v)v=rr;if(pp>p)p=pp;}
if(v*9n/100n>p)p=v*9n/100n;A(v===BigInt(r.bestR12)&&p===BigInt(r.bestP12));checks+=2;}
return {a6:a6.map(String),checks,endpoint:R.thermal.rows.filter(r=>[194,195].includes(r.T_1e4)).map(r=>[r.T_1e4,r.bestR12,r.bestP12])};}
