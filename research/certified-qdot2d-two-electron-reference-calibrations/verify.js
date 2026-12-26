const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a},F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("den");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},A=(a,b)=>F(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),S=(a,b)=>A(a,[-b[0],b[1]]),M=(a,b)=>F(a[0]*b[0],a[1]*b[1]),D=(a,b)=>F(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],str=a=>a.join("/"),parse=s=>{let [a,b=""]=String(s).split(".");return F(BigInt(a+b),10n**BigInt(b.length))},z=F(0),one=F(1);
function atan(k,n){let s=z,K=BigInt(k);for(let j=0;j<n;j++)s=A(s,F(j%2?-1n:1n,BigInt(2*j+1)*K**BigInt(2*j+1)));let t=A(s,F(n%2?-1n:1n,BigInt(2*n+1)*K**BigInt(2*n+1)));return cmp(s,t)<0n?[s,t]:[t,s]}
function isqrt(n){let l=0n,h=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(h-l>1n){let x=(h+l)>>1n;if(x*x<=n)l=x;else h=x}return l}
function sqrtBounds(x,d=10n**70n){let t=isqrt(x[0]*d*d/x[1]);return [F(t,d),F(t+1n,d)]}
function piBounds(){let a=atan(5,110),b=atan(239,45);return[S(M(F(16),a[0]),M(F(4),b[1])),S(M(F(16),a[1]),M(F(4),b[0]))]}
function interval(a,b,root){return cmp(b,z)>=0n?[A(a,M(b,root[0])),A(a,M(b,root[1]))]:[A(a,M(b,root[1])),A(a,M(b,root[0]))]}
function outward(v,n,upper){let t=10n**BigInt(n),x=v[0]*t,d=v[1],q=x/d,r=x%d;if(upper&&r>0n)q++;if(!upper&&r<0n)q--;return F(q,t)}
function trial(P){let p=P.map(parse),w=F(1,2),mu=parse("1.1597721499943");if(cmp(p[0],p[1]))throw Error("cusp");let pb=piBounds(),rt=[sqrtBounds(pb[0])[0],sqrtBounds(pb[1])[1]],I=[F(2),F(2)];for(let k=0;k<2*p.length;k++)I[k+2]=M(F(2*(k+2)),I[k]);
function ip(a,b){let s=[z,z];for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)s[(i+j)%2]=A(s[(i+j)%2],M(M(a[i],b[j]),I[i+j]));return interval(s[0],s[1],rt)}
let L=p.map((v,k)=>A(A(M(M(w,F(k+1)),v),p[k+1]||z),M(F(-((k+2)**2)),p[k+2]||z))),r=L.map((v,k)=>S(v,M(mu,p[k]))),N=ip(p,p),E0=ip(p,L),R0=ip(r,r);
if(cmp(N[0],z)<=0n||cmp(E0[0],z)<=0n)throw Error("positive norm");let EL=D(E0[0],N[1]),EU=D(E0[1],N[0]),V=D(R0[1],N[0]),gap=S(F(3,2),EU);if(cmp(gap,z)<=0n||cmp(V,z)<0n)throw Error("Temple gate");let lower=A(w,S(EL,D(V,gap))),upper=A(w,EU);
return {d:p.length-1,lo:str(outward(lower,15,false)),hi:str(outward(upper,15,true)),residualUpper:str(outward(V,65,true)),relativeLo:str(outward(EL,20,false)),relativeHi:str(outward(EU,20,true)),gapLower:str(outward(gap,20,false))}
}

function calibration(){let p=[F(1),F(1)],w=F(1),L=p.map((v,k)=>A(A(M(M(w,F(k+1)),v),p[k+1]||z),M(F(-((k+2)**2)),p[k+2]||z)));if(L.some((v,k)=>cmp(v,M(F(2),p[k]))!==0n)||cmp(p[0],p[1])!==0n)throw Error("Hooke");return {omega:"1",relative:"2",com:"1",total:"3",positivePolynomial:true}}
function verify(W){let results=W.map(a=>{let x=trial(a.p);for(let k of Object.keys(x))if(x[k]!==a[k])throw Error(k);return x});let x=results.at(-1),lo=F(...x.lo.split("/")),hi=F(...x.hi.split("/"));if(cmp(S(hi,lo),F(1,10n**13n))>=0n)throw Error("wide");let bad=W.at(-1).p.slice();bad[1]=".9999";let rejected=false;try{trial(bad)}catch{rejected=true}if(!rejected)throw Error("cusp control");return {results,calibration:calibration(),cuspRejected:rejected}}
