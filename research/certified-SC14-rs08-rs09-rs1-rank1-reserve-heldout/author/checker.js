function donorSchur(H){
const S=10n**24n,T=10n**12n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),dec=s=>{let[a,b=""]=String(s).split(".");return BigInt(a+b)*10n**BigInt(24-b.length)},kl=326932919761n*T,ku=326932919762n*T,vl=40965153196n*T,vu=40965153197n*T,sl=-2556038366014n*T,su=-2556038366011n*T;
let hist=new Map;function add(k,c,d){hist.set(k,(hist.get(k)||0n)+ce(S*c,d))}for(let[k,d,c]of H.op)add(k,BigInt(c),BigInt(d)**2n);for(let[k,d,e,c]of H.same)add(k,BigInt(c)*BigInt(d-e)**2n,BigInt(d)*BigInt(d)*BigInt(e)*BigInt(e));
let out=[];for(let donor of [1,3])for(let[r,L0,U0]of [[8,"13.911646","15.026373793293"],[9,"9.905392","10.910705907407"],[10,"7.105686","8.058464342292"]]){
let n=BigInt(r),dn=BigInt(donor*10),L=dec(L0),U=dec(U0),a=fl(kl*400n*(dn-n),n*n*dn),b=fl((donor===1?7105686n:-1589602n)*S*dn,1000000n*n),hL=fl(12n*kl*400n,n*n)+fl((sl-ce(51n*vu,2n))*20n,n),hU=ce(12n*ku*400n,n*n)+ce((su-fl(51n*vl,2n))*20n,n),z=hU-12n*a-b,v=ce(vu*20n,n),v2=ce(v*v,S),R=BigInt(H.R),M=R+1n;
if(a<=0n){out.push({donor,r,L,U,a,b,hL,hU,z,nonwin:"zero kinetic tail"});continue}if(z<=0n)throw Error("z");let tailOp=ce(v2*S*49n*(40n*R*R+2n),a*5n*R**5n),tailSame=ce(v2*S*21n*16n*(M+1n)**2n*M*M*(168n*R*R+10n),a*(M-2n)**4n*35n*R**7n);
function check(E){let D=k=>a*BigInt(k)+b-E,g=D(14),guard=a*(12n+(R-1n)**2n-4n*(R-1n))+b-E;if(g<=0n||guard<=0n)return{E,g,guard,pass:false,nonwin:"guard"};let B=tailOp+tailSame;for(let[k,w]of hist)B+=ce(v2*w,D(k));let C=ce(B*z,B+z),margin=hL-E-C,plain=hL-E-B;return{E,g,guard,B,C,margin,plain,pass:margin>0n,passPlain:plain>0n}}
let tests=[check(L+S/100n),check(L+5n*S/100n)],iterations=[];if(tests[0].pass){let lo=L+S/100n,hi=U;for(let i=0;i<20;i++){let m=(lo+hi)/2n,c=check(m);iterations.push(c);if(c.pass)lo=m;else hi=m}tests.push(check(lo))}
out.push({donor,r,L,U,a,b,hL,hU,z,tailOp,tailSame,tests,iterations})
}return JSON.parse(JSON.stringify({groups:hist.size,hist:Array.from(hist).sort((a,b)=>a[0]-b[0]),out},(k,v)=>typeof v==="bigint"?String(v):v))}
