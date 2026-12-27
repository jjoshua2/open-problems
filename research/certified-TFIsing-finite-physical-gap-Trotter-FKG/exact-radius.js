function radius(N,D=1000000000n){
function seq(r){let p=1n,t=r, vals=[p,t]; for(let i=2;i<=N;i++){let u=r*t-D*D*p;vals.push(u);p=t;t=u}return vals}
function good(r){let a=seq(r);return a.slice(0,N).every(x=>x>0n)&&a[N]>=0n}
let l=0n,u=2n*D;while(u-l>1n){let m=(l+u)/2n;if(good(m))u=m;else l=m}
let upper=seq(u),lower=seq(l);if(!upper.slice(0,N).every(x=>x>0n)||upper[N]<0n||!lower.slice(0,N).every(x=>x>0n)||lower[N]>=0n)throw Error("radius direction");
return {D:String(D),rlo:String(l),rhi:String(u),positiveUpper:upper.slice(0,N).map(String),positiveLower:lower.slice(0,N).map(String),endUpper:String(upper[N]),endLower:String(lower[N])}}
function gap(L,h2){let r=radius(L),D=BigInt(r.D),hi=2n*BigInt(r.rhi),lo=2n*BigInt(r.rlo),h=BigInt(h2);let t=h*(h*D-2n*hi);let E=1000000000n;let gg=null;if(t>0n){let l=0n,u=h*E+1n;while(u-l>1n){let m=(u+l)/2n;if(m*m*D<=t*E*E)l=m;else u=m}if(l*l*D>t*E*E)throw Error("sqrt");gg=String(l)+"/"+E}return {L,h2,nn:2*L*(L-1),N:L*L,rhoLo:String(lo)+"/"+D,rhoHi:String(hi)+"/"+D,gapLower:gg,failed: h*D<=2n*lo,certificate:r}}