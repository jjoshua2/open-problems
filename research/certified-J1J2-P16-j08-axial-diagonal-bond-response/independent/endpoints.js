function endpoints(calc,nDigits){
const F=10n**BigInt(nDigits),T=10n**12n,C2=-9776000000000n;
const fl=(n,d)=>{if(d<=0n)throw Error("denominator");let q=n/d;return n<0n&&q*d!==n?q-1n:q},ce=(n,d)=>-fl(-n,d);
function roots(n,d){if(n<0n||d<=0n)throw Error("sqrt");let a=0n,b=1n;while(b*b*d<=n)b*=2n;while(b-a>1n){let z=(b+a)/2n;if(z*z*d<=n)a=z;else b=z;}return [a,a*a*d===n?a:b]}
const format=x=>{let s=(x<0n?-x:x).toString().padStart(nDigits+1,"0");return(x<0n?"-":"")+s.slice(0,-nDigits)+"."+s.slice(-nDigits);};
const fmtPair=x=>x.map(format);
function res(row){let m=Object.fromEntries(Object.entries(row).map(([k,v])=>[k,BigInt(v)]));let N=m.n,H=m.hh;let dist=20n*N*C2-H*T;if(dist<=0n||m.delta<0n)throw Error("pole");
 return {...m,dist,err:roots(2n*m.delta*(T*F)**2n,dist*dist)[1],R:[fl(H*T,20n*N),ce(H*T,20n*N)]};}
const [pG,pE]=calc.initial.map(res),[g,e]=calc.refined.map(res),ex=Object.fromEntries(Object.entries(calc.exact).map(([k,v])=>[k,BigInt(v)]));
function absoluteAmp(c,h,k){
 let r=roots(c*c*F*F,128n*128n*h.n*k.n),eps=ce(3n*(h.err+k.err),4n);
 return [r[0]>eps?r[0]-eps:0n,r[1]+eps]
}
const amp=absoluteAmp(ex.c,g,e),old=absoluteAmp(ex.c0,pG,pE),first=[fl(amp[0]*amp[0],F),ce(amp[1]*amp[1],F)];
function total(n){let l=fl(n*F,128n*128n*g.n),u=ce(n*F,128n*128n*g.n),eps=ce(9n*g.err,8n);return [l>eps?l-eps:0n,u+eps]}
const A=total(ex.nA),B=total(ex.nB),frac=[fl(first[0]*F,A[1]),ce(first[1]*F,A[0])];
const loGap=238580926978n,hiGap=259162002613n,selGap=259580926978n;
const Achi=fl(128n*first[0]*T,hiGap),Bchi=ce(128n*B[1]*T,selGap),Bgen=ce(128n*B[1]*T,loGap),Bmin=fl(128n*B[0]*1000n,53246n);
return{initial:[pG,pE].map(x=>({...x})),refined:[g,e].map(x=>({...x})),initialAmplitude:fmtPair(old),intervals:{amplitude:fmtPair(amp),WA:fmtPair(A),WB:fmtPair(B),firstWeight:fmtPair(first),firstFraction:fmtPair(frac),chiAlo:format(Achi),chiBhi:format(Bchi),chiGeneric:format(Bgen),chiBpositiveLower:format(Bmin),ratio:format(fl(Achi*F,Bchi)),genericRatio:format(fl(Achi*F,Bgen))},
gates:{primary:Achi>=2n*Bchi,matchedPrimary:Achi>=2n*Bgen,fraction:2n*frac[0]>=F,positiveDiagonal:B[0]>0n}};
}