function altCert(m,ham){
const Z=BigInt(m.Z),P=BigInt(m.Pn),PN=BigInt(m.PN),K=BigInt(m.Kall),C=BigInt(m.Kcross),HZ=BigInt(ham.Z),H=BigInt(ham.H),H2=BigInt(ham.K),V=HZ*H2-H*H,eps=8725963499838n,S=10n**50n,T=10n**12n,Ed=10n**15n, L=-10291999438226n,U=-10291988626865n,beta=-10150n,den=1000n;
const fd=(n,d)=>n<0n?-((-n+d-1n)/d):n/d,cd=(n,d)=>-fd(-n,d),sqrt=n=>{if(n===0n)return 0n;let x=1n<<BigInt((n.toString(2).length+1)>>1);while(true){let y=(x+n/x)/2n;if(y>=x)return x;x=y}},rt=(a,b)=>sqrt(fd(a*S*S,b)),ru=(a,b)=>{let x=rt(a,b);return x*x*b===a*S*S?x:x+1n};
let pole=beta*HZ-den*H;if(pole<=0n||String(V)!==ham.V||eps**2n*pole**2n< V*den**2n*Ed**2n)throw Error("fidelity");
let muLo=fd(H*T,HZ),muHi=cd(H*T,HZ),temple=fd((H*pole-den*V)*T,HZ*pole);if(muHi!==U||temple!==L)throw Error("Temple");
let d2=eps**2n,ds=Ed**2n,cs=ds-d2;if(d2*Z>P*ds||d2*Z>(Z-P)*ds)throw Error("angle");
let r=rt(P*cs,Z*ds)-ru((Z-P)*d2,Z*ds),t=ru(P*cs,Z*ds)+ru((Z-P)*d2,Z*ds);if(r<0n)throw Error("sqrt");
let p=[fd(r*r,S),cd(t*t,S)],hxiN=(U-L)*ds+(U+16n*T)*d2,hxiD=2n*T*ds,er=ru(hxiN,hxiD);
let a=rt(PN,Z)-er,b=ru(PN,Z)+er, pn=[a>0n?fd(a*a,S):0n,cd(b*b*ds,S*cs)];
let k=[fd(K*S,Z)-cd(8n*eps*S,Ed),cd(K*S,Z)+cd(8n*eps*S,Ed)],cap=ru(12n,1n),err=cd(2n*cap*eps,Ed),direct=[fd(C*S,Z)-err,cd(C*S,Z)+err];
let id=[fd(2n*(L+4n*T)*p[1],T)-8n*pn[1],cd(2n*(U+4n*T)*p[0],T)-8n*pn[0]];
let both=[id[0]>direct[0]?id[0]:direct[0],id[1]<direct[1]?id[1]:direct[1]],frac=[fd(-both[1]*S,-k[0]),cd(-both[0]*S,-k[1])];if(k[1]>=0n||both[1]>=0n)throw Error("sign");let gain=fd((direct[1]-direct[0]-both[1]+both[0])*1000000n,direct[1]-direct[0]);return JSON.parse(JSON.stringify({temple,muHi,eps,p,pn,hxi:[fd(hxiN*S,hxiD),cd(hxiN*S,hxiD)],k,direct,id,both,frac,gain},(_,x)=>typeof x==="bigint"?String(x):x))
}