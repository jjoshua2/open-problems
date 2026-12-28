function check(){
const F=10n**30n,T=10n**12n;
let lo=17n*F/10n,hi=2n*F,poly=x=>x*x*x-F*x*x-2n*F*F*x+F**3n;
while(hi-lo>1n){let m=(lo+hi)/2n;if(poly(m)<0n)lo=m;else hi=m}
if(poly(lo)>=0n||poly(hi)<=0n)throw Error("root");
let fl=(a,b)=>a<0n?-((-a+b-1n)/b):a/b,ce=(a,b)=>-fl(-a,b);
let evalx=x=>[2n*F*F,x*F,x*x-2n*F*F,x*x-x*F-F*F];
let low=evalx(lo),high=evalx(hi);
if(!(low[0]>high[1]&&low[1]>high[2]&&low[2]>high[3]&&low[3]>0n))throw Error("shell order");
// k=4,5,6,7 are negatives of k=3,2,1,0 positive cos (since k->7−k).
function free(nu,nd){function p(n,x){let g=evalx(x),occ=[g[0],g[1],g[1],g[2],g[2],g[3],g[3],-g[3],-g[3],-g[2],-g[2],-g[1],-g[1],-g[0]];return -occ.slice(0,n).reduce((s,v)=>s+v,0n)}
return [p(nu,hi)+p(nd,hi),p(nu,lo)+p(nd,lo)]}
let den=F*F;
function ray(nu,nd){let k=free(nu,nd);return [fl((14n*k[0]+BigInt(nu*nd)*den)*T,14n*den),ce((14n*k[1]+BigInt(nu*nd)*den)*T,14n*den)]}
let m2=free(6,2),m2L=fl(m2[0]*T,den),m2U=ce(m2[1]*T,den),paired=ray(4,4),triplet=ray(5,3),prior=-11981328383718n,margin=m2L-triplet[1],pairedMargin=m2L-paired[1],oldMargin=m2L-prior;
return JSON.parse(JSON.stringify({x:[lo,hi],poly:[poly(lo),poly(hi)],freeM2:[m2L,m2U],paired,triplet,oldU:prior,margin,pairedMargin,oldMargin,strictTripletOverPaired:paired[0]-triplet[1],gain:prior-triplet[1],primary:margin>=100000000000n,matchedOld:oldMargin>=100000000000n},(_,x)=>typeof x==="bigint"?String(x):x))
}
console.log(JSON.stringify(check(),null,2));