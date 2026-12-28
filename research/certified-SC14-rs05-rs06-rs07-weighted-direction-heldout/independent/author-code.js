function align(hists){
const S=10n**24n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),root=n=>{if(n<0n)throw Error("root");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}},sqrtL=x=>root(x*S),sqrtU=x=>{let n=x*S,z=root(n);return z*z===n?z:z+1n},dec=s=>{let[a,b=""]=String(s).split(".");return BigInt(a+b)*10n**BigInt(24-b.length)},kl=326932919761n*10n**12n,ku=326932919762n*10n**12n,vl=40965153196n*10n**12n,vu=40965153197n*10n**12n,sl=-2556038366014n*10n**12n,su=-2556038366011n*10n**12n;
let out=[];for(let donor of [1,3])for(let [r,L0,U0] of [[5,"47.015","48.056135338744"],[6,"29.46573","31.042483647566"],[7,"19.918654","21.216503409012"]]){let n=BigInt(r),L=dec(L0),U=dec(U0),dn=BigInt(10*donor), A=fl(kl*400n*(dn-n),n*n*dn),b=fl((donor===1?7105686n:-1589602n)*S*dn,1000000n*n),D=k=>A*BigInt(k)+b-U,g=D(14),hL=fl(12n*kl*400n,n*n)+fl((sl-ce(51n*vu,2n))*20n,n),hU=ce(12n*ku*400n,n*n)+ce((su-fl(51n*vl,2n))*20n,n),delta=hL-U,deltaU=hU-L,Qc=U+g,eEval=Qc>=hU?L:U,pLo=fl((Qc-eEval)*S,Qc+hU-2n*eEval);
if(g<=0n||delta<=0n){out.push({donor,r,g,delta,nonwin:"guard"});continue}let v=ce(vu*20n,n),v2=ce(v*v,S),B=ce(497030333916225n*10n**12n,n*n),scalar=fl(delta*g,B); // δ*g/B in ticks
let rows=[];for(let H of hists){let R=BigInt(H.R),M=R+1n,op=0n,same=0n,oplo=0n,samelo=0n,C2lo=0n,C2up=0n,C3up=0n,vlo=fl(vl*20n,n),v2lo=fl(vlo*vlo,S);
for(let [k,d,c]of H.op){let den=BigInt(d)**2n*D(k),num=v2*S*BigInt(c);if(den<=0n)throw Error("den");op+=ce(num,den);C2lo+=fl(v2lo*S*S*BigInt(c),BigInt(d)**2n*D(k)**2n);C2up+=ce(num*S,den*D(k));C3up+=ce(num*S*S,den*D(k)**2n)}
for(let [k,d,e,c]of H.same){let num=v2*S*BigInt(c)*BigInt(d-e)**2n,den=BigInt(d*e)**2n*D(k);same+=ce(num,den);C2lo+=fl(v2lo*S*S*BigInt(c)*BigInt(d-e)**2n,BigInt(d*e)**2n*D(k)**2n);C2up+=ce(num*S,den*D(k));C3up+=ce(num*S*S,den*D(k)**2n)}
let guard=A*(12n+(R-1n)**2n-4n*(R-1n))+b-U;if(guard<=0n)throw Error("tail guard");
let tailOp=ce(v2*S*49n*(40n*R*R+2n),A*5n*R**5n),tailSame=ce(v2*S*21n*16n*(M+1n)**2n*M*M*(168n*R*R+10n),A*(M-2n)**4n*35n*R**7n),R2=R-2n,tailGeneric=ce(v2*S*91n*(40n*R2*R2+2n),A*5n*R2**5n),BD=op+same+tailOp+tailSame,BDg=op+same+tailGeneric;
let Dtail=A*M*M;C2up+=ce((tailOp+tailSame)*S,Dtail);C3up+=ce((tailOp+tailSame)*S*S,Dtail*Dtail);let f=(BD-delta)*C3up,rt=root(f),cross=rt*rt===f?rt:rt+1n,signal=C2lo>cross?C2lo-cross:0n,ordinaryW=fl(pLo*signal*signal,(S-pLo)*C2up);let cos=fl(delta*S,BD),cosG=fl(delta*S,BDg),ratio=fl(cos*S,scalar+1n),err=S-cos;
let ord=fl(delta*delta*pLo,B*(S-pLo)), // ticks: δ² p/(B(1-p))
pRoot=sqrtL(pLo),uncalibrated=sqrtU(err)+S-pRoot;
rows.push({R:H.R,op,same,C2lo,C2up,C3up,ordinaryW,signal,tailOp,tailSame,tailGeneric,BD,BDg,cos,cosG,ratio,err,ord,uncalibrated,guard})
}
out.push({donor,r,L,U,A,b,g,Qc,hL,hU,delta,deltaU,pLo,B,scalar,rows})}
return JSON.parse(JSON.stringify(out,(k,v)=>typeof v==="bigint"?String(v):v));
}return align;