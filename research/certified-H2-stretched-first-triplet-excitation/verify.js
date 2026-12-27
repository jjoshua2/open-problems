// Exact rational replay: actual stretched H2 R10/R15 first excited spin and parity.
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a};
function f(a,b=1n){a=BigInt(a);b=BigInt(b);if(b===0n)throw Error("zero");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]}
const add=(a,b)=>f(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>f(a[0]*b[0],a[1]*b[1]),div=(a,b)=>f(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>{let d=a[0]*b[1]-a[1]*b[0];return d<0n?-1:d>0n?1:0},sq=a=>mul(a,a),max=(a,b)=>cmp(a,b)>0?a:b,min=(a,b)=>cmp(a,b)<0?a:b;
const Z=f(0),O=f(1),SCALE=10n**12n;
function floor(a){let n=a[0]*SCALE,d=a[1],q=n/d;return n<0n&&n%d!==0n?q-1n:q}
function ceil(a){return -floor(neg(a))}
function I(a,b=a){if(cmp(a,b)>0)throw Error("interval");return[a,b]}
function ia(a,b){return I(add(a[0],b[0]),add(a[1],b[1]))}
function is(a,b){return I(sub(a[0],b[1]),sub(a[1],b[0]))}
function im(a,b){let p=[mul(a[0],b[0]),mul(a[0],b[1]),mul(a[1],b[0]),mul(a[1],b[1])];return I(p.reduce(min),p.reduce(max))}
function id(a,b){if(cmp(b[0],Z)<=0)throw Error("denominator");return im(a,I(div(O,b[1]),div(O,b[0])))}
const C=n=>I(f(n)),scale=(a,x)=>im(a,I(x));
function expminus(n){ // positive Taylor sum of exp(n) and geometric bound on the tail, invert
 let term=O,sum=O;
 for(let k=1;k<=160;k++){term=mul(term,f(n,k));sum=add(sum,term)}
 let first=mul(term,f(n,161)),ratio=f(n,162),tail=div(first,sub(O,ratio));
 return I(div(O,add(sum,tail)),div(O,sum));
}
const data=[
 {R:10,h0:f(-60059,100000),h1:f(-3,10),L:f(-1000045900315n,SCALE),U:f(-1000008108208777n,1000000000000000n),gapGate:f(5,100000)},
 {R:15,h0:f(-567,1000),h1:f(-3,10),L:f(-1000000711092n,SCALE),U:f(-1000000625101506n,1000000000000000n),gapGate:f(1,1000000)}
];
function row(d){const {R,h0,h1,L,U,gapGate}=d,r=BigInt(R),x=expminus(R),x2=im(x,x),S=scale(x,f(3n+3n*r+r*r,3)),K=scale(x,f(1n+r)),J=is(I(f(1,r)),scale(x2,f(r+1n,r)));
 const Eplus=is(I(f(-1,2)),id(ia(J,K),ia(C(1),S))),Eminus=is(I(f(-1,2)),id(is(J,K),is(C(1),S)));
 if(cmp(Eplus[1],h1)>=0||cmp(Eminus[1],h1)>=0)throw Error("rank exact");
 let G=sub(h1,h0),eps=div(sub(max(Eplus[1],Eminus[1]),h0),G);if(cmp(eps,Z)<0||cmp(eps,O)>=0)throw Error("eps");
 let D2=sub(mul(f(2),eps),sq(eps));
 const M=scale(x,add(add(add(add(f(r**4n,60),f(r**3n,4)),f(5n*r*r,4)),f(3n*r)),f(3)));
 const SS=im(S,S),SM=im(S,M),Ieven=id(ia(C(6),scale(SM,f(2))),ia(C(1),SS)),Iodd=id(is(C(6),scale(SM,f(2))),is(C(1),SS));
 if(cmp(Ieven[1],f(7))>=0||cmp(Iodd[1],f(7))>=0)throw Error("ionic reserve");
 const w=f(3,8),worst=sub(O,D2);
 if(cmp(div(f(5),add(f(25,4),f(7))),w)<=0)throw Error("w");
 function psd(l){return cmp(l,G)<=0&&cmp(l,mul(w,worst))<=0&&cmp(add(sub(sq(l),mul(add(G,w),l)),mul(mul(G,w),worst)),Z)>=0}
 let a=0n,b=floor(min(G,mul(w,worst)))+1n;while(b-a>1n){let m=(a+b)/2n;if(psd(f(m,SCALE)))a=m;else b=m}let lam=f(a,SCALE);if(!psd(lam)||psd(f(a+1n,SCALE)))throw Error("lambda");
 let base=add(mul(f(2),h0),f(1,r)),bare=add(base,G),pole=add(base,lam);
 // Neutral direct H expectation = -1 + W0; exact W0<0 from previous audited Newton formula.
 let W0=scale(x2,f(-(4n*r**3n+18n*r*r-15n*r-24n),24n*r));if(cmp(W0[1],Z)>=0)throw Error("W0");
 // Antisymmetric HL: minus exchange Coulomb X is nonpositive; omit X>=0.
 const norm=is(C(1),SS);if(cmp(norm[0],Z)<=0)throw Error("norm");
 let upperA=ia(C(-1),id(is(ia(W0,scale(im(S,K),f(2))),scale(SS,f(1,r))),norm))[1];
 let coarse=ia(C(-1),id(scale(im(S,K),f(2)),norm))[1];if(cmp(upperA,coarse)>0)throw Error("coarse");
 let Ut=f(ceil(upperA),SCALE),gapUpper=sub(Ut,L),isolation=sub(pole,Ut);
 if(cmp(U,pole)>=0||cmp(Ut,pole)>=0||cmp(Ut,bare)>=0||cmp(isolation,f(1,10))<0||cmp(gapUpper,gapGate)>0)throw Error("gate");
 // Without pair reserve symmetric odd has an unconstrained low product direction; base below trial, no spin conclusion.
 if(cmp(base,Ut)>=0)throw Error("control");
 const lo=x=>floor(x).toString(),hi=x=>ceil(x).toString(),iv=x=>[lo(x[0]),hi(x[1])];
 return {R,scale:SCALE.toString(),source_L:[lo(L),hi(L)],source_U:[lo(U),hi(U)],S:iv(S),K:iv(K),J:iv(J),Eplus:iv(Eplus),Eminus:iv(Eminus),epsUpper:hi(eps),productDefectUpper:hi(D2),Ieven_d2:iv(Ieven),Iodd_d2:iv(Iodd),lambdaLower:lo(lam),bareEssentialFloor:lo(bare),symmetricOddBareFloor:lo(base),otherSpatialPole:lo(pole),W0:iv(W0),tripletU:hi(Ut),coarseTripletU:hi(coarse),tripletGapUpper:hi(gapUpper),otherSpatialIsolationLower:lo(isolation),bareControl:"nonwin"};
}
function run(){return data.map(row)}

console.log(JSON.stringify(run(),null,2));
