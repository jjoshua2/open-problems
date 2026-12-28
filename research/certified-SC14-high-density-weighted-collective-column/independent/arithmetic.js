function calc(hists){
let S=10n**36n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),dec=s=>{let[a,b=""]=String(s).split(".");return BigInt(a+b)*10n**BigInt(36-b.length)},root=n=>{let l=0n,u=1n<<BigInt((n.toString(2).length+2)>>1);while(u-l>1n){let m=(l+u)>>1n;if(m*m<=n)l=m;else u=m}return l},sqrtUp=n=>{let z=root(n);return z*z===n?z:z+1n};
let kL=326932919761n*10n**24n,kU=326932919762n*10n**24n,vL0=40965153196n*10n**24n,vU0=40965153197n*10n**24n,selfL=-2556038366014n*10n**24n,selfU=-2556038366011n*10n**24n,ans=[];
for(let [r,l,u]of [[2,"355.41","355.688927058265"],[3,"149.3","149.756153062972"],[4,"78.85","79.492678531535"]]){let n=BigInt(r),L=dec(l),U=dec(u),a=fl(kL*40n*(10n-n),n*n),b=fl(dec("7.105686")*10n,n),D=K=>a*BigInt(K)+b-U,g=D(14),hL=fl(12n*kL*400n,n*n)+fl((2n*selfL-51n*vU0)*10n,n),hU=ce(12n*kU*400n,n*n)+ce((2n*selfU-51n*vL0)*10n,n),delta=hL-U,p=fl((g+U-L)*S,g+U+hU-2n*L),B=ce(dec("497.030333916225"),n*n),scalar=fl(delta*g,B),vL=fl(vL0*20n,n),vU=ce(vU0*20n,n),v2L=fl(vL*vL,S),v2U=ce(vU*vU,S),rows=[];
for(let H of hists){let R=BigInt(H.R),M=R+1n,fin1=0n,C2L=0n,C2U=0n,C3U=0n;
function add(k,d,numer){let z=D(k),x=numer*v2U;fin1+=ce(x*S,d*z);C2L+=fl(numer*v2L*S*S,d*z*z);C2U+=ce(x*S*S,d*z*z);C3U+=ce(x*S**3n,d*z**3n)}
for(let [k,d,c]of H.op)add(k,BigInt(d)**2n,BigInt(c));for(let [k,d,e,c]of H.same)add(k,(BigInt(d)*BigInt(e))**2n,BigInt(c)*BigInt(d-e)**2n);
let tailOp=ce(49n*v2U*S*(40n*R*R+2n),5n*a*R**5n),tailSame=ce(21n*v2U*S*16n*(M+1n)**2n*M*M*(168n*R*R+10n),35n*a*(M-2n)**4n*R**7n),tail=tailOp+tailSame,BD=fin1+tail,m=R-2n,generic=ce(91n*v2U*S*(40n*m*m+2n),5n*a*m**5n),BDg=fin1+generic;
if(a*(12n+(R-1n)**2n-4n*(R-1n))+b-U<=0n)throw Error("tail guard");
let dt=a*M*M;C2U+=ce(tail*S,dt);C3U+=ce(tail*S*S,dt*dt);let cos=fl(delta*S,BD),err=S-cos,signal=C2L-sqrtUp((BD-delta)*C3U);if(signal<0n)signal=0n;let ordinary=fl(p*signal*signal,(S-p)*C2U),raw=fl(delta*delta*p,B*(S-p)),uncal=sqrtUp(err*S)+S-root(p*S);
rows.push({R:H.R,fin1,tailOp,tailSame,BD,BDg,C2L,C2U,C3U,cos,err,ordinary,raw,uncal,scalar,ratio:fl(cos*S,scalar+1n)})
}ans.push({r,a,b,g,hL,hU,delta,p,B,rows})}
return JSON.parse(JSON.stringify(ans,(k,v)=>typeof v==='bigint'?String(v):v))
}return calc;