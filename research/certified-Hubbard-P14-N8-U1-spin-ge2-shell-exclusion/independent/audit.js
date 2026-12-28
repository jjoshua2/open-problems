function audit(ref){
const F=10n**30n,T=10n**12n,fl=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),ce=(n,d)=>-fl(-n,d),poly=n=>n*n*n-F*n*n-2n*F*F*n+F**3n;
// independent decimal digit refinement instead of binary interval
let x=1n*F;for(let step=F/10n;step>=1n;step/=10n){for(let d=0;d<9&&poly(x+step)<0n;d++)x+=step;}
let lo=x,hi=x+1n;if(poly(lo)>=0n||poly(hi)<=0n)throw Error("root");
if([lo,hi].map(String).join()!==ref.x.join()||[poly(lo),poly(hi)].map(String).join()!==ref.poly.join())throw Error("root receipt");
// exact cyclotomic arithmetic Q[z]/Phi14, verify 14-site Fourier orthogonality and graph eigenvectors.
const zero=()=>Array(6).fill(0n),one=[1n,0n,0n,0n,0n,0n],add=(a,b)=>a.map((x,i)=>x+b[i]),neg=a=>a.map(x=>-x),mul=(a,b)=>{let c=Array(11).fill(0n);for(let i=0;i<6;i++)for(let j=0;j<6;j++)c[i+j]+=a[i]*b[j];for(let i=10;i>=6;i--){let v=c[i];for(let j=0;j<6;j++)c[i-6+j]+=v*(j%2?1n:-1n)}return c.slice(0,6)},eq=(a,b)=>a.join()===b.join(),z=[0n,1n,0n,0n,0n,0n],Z=[one];for(let i=1;i<=14;i++)Z.push(mul(Z.at(-1),z));if(!eq(Z[14],one)||[1,2,7].some(i=>eq(Z[i],one)))throw Error("primitive");
const pow=k=>Z[(k%14+14)%14];for(let k=0;k<14;k++)for(let l=0;l<14;l++){let s=zero();for(let j=0;j<14;j++)s=add(s,pow((l-k)*j));if(!eq(s,k===l?one.map(x=>14n*x):zero()))throw Error("Fourier orthogonal");}
for(let k=0;k<14;k++)for(let j=0;j<14;j++){let action=neg(add(pow(k*((j+1)%14)),pow(k*((j+13)%14)))),eps=neg(add(pow(k),pow(-k)));if(!eq(action,mul(eps,pow(k*j))))throw Error("ring eigenvector");}
let X=add(z,pow(-1)),X2=mul(X,X),X3=mul(X2,X);if(!eq(add(add(add(X3,neg(X2)),neg(X.map(x=>2n*x))),one),zero()))throw Error("cubic identity");
const shell=[2n*F*F,lo*F,lo*lo-2n*F*F,lo*lo-lo*F-F*F],shellHi=[2n*F*F,hi*F,hi*hi-2n*F*F,hi*hi-hi*F-F*F];for(let i=1;i<4;i++)if(shell[i-1]<=shellHi[i]||shell[i]<=0n)throw Error("shell order");
// independently generate k shell as polynomial coefficients from Chebyshev recurrence reduced mod cubic.
const qp=(a,b)=>a.map((x,i)=>x+b[i]),qneg=a=>a.map(x=>-x),timesX=a=>[-a[2],a[0]+2n*a[2],a[1]+a[2]],cos=[[2n,0n,0n],[0n,1n,0n]];for(let k=2;k<=14;k++)cos.push(qp(timesX(cos[k-1]),qneg(cos[k-2])));if(cos[14].join()!==cos[0].join()||cos[7].join()!=="-2,0,0")throw Error("cos");
for(let k=0;k<14;k++){let [a,b,c]=cos[k],val=add(add(one.map(q=>q*a),X.map(q=>q*b)),X2.map(q=>q*c));if(!eq(val,add(pow(k),pow(-k))))throw Error("Fourier polynomial");}
let sumK=(a,b)=>[...a,...b].map(k=>qneg(cos[(k+14)%14])).reduce(qp,[0n,0n,0n]),M2=sumK([0,1,-1,2,-2,3],[0,1]),paired=sumK([0,1,-1,2],[0,1,-1,2]),triplet=sumK([0,1,-1,2,-2],[0,1,-1]);
if(M2.join()!=="1,-2,-3"||paired.join()!=="0,-4,-2"||triplet.join()!==paired.join())throw Error("sums");
function bound(q,a,b){let [c,l,k]=q,at=x=>c*F*F+l*x*F+k*x*x,lv=at(hi),uv=at(lo);if(l>0n||k>0n||lv>uv)throw Error("monotone");let n=BigInt(a*b),den=14n*F*F;return[fl((14n*lv+n*F*F)*T,den),ce((14n*uv+n*F*F)*T,den)]}
let m2=bound(M2,0,0),p=bound(paired,4,4),t=bound(triplet,5,3),prior=-11981328383718n,margin=m2[0]-t[1],pairMargin=m2[0]-p[1],oldMargin=m2[0]-prior;
for(let[k,v]of Object.entries({freeM2:m2,paired:p,triplet:t,margin,pairedMargin:pairMargin,oldMargin,strictTripletOverPaired:p[0]-t[1],gain:prior-t[1]}))if(Array.isArray(v)?v.map(String).join()!==ref[k].join():String(v)!==ref[k])throw Error(k);
// momentum Fock CAR for exact S+ and S−; normalized ladder image has squared coefficient norm2.
const bits=a=>a.map(k=>(k+14)%14),word=(up,dn)=>[...bits(up),...bits(dn).map(k=>k+14)].reduce((w,k)=>w|(1n<<BigInt(k)),0n),pop=x=>{let n=0;while(x){x&=x-1n;n++}return n},op=(w,j,i)=>{let b=1n<<BigInt(i),a=1n<<BigInt(j);if(!(w&b))return null;let s=pop(w&(b-1n))%2?-1n:1n;w^=b;if(w&a)return null;s*=pop(w&(a-1n))%2?-1n:1n;return[w|a,s]};
function ladder(v,up){let z=new Map;for(let[w,a]of v)for(let i=0;i<14;i++){let t=op(w,up?i:i+14,up?i+14:i);if(t)z.set(t[0],(z.get(t[0])||0n)+t[1]*a)}return new Map([...z].filter(x=>x[1]))}
let sing=new Map([[word([0,1,-1,2],[0,1,-1,2]),1n]]),trip=new Map([[word([0,1,-1,2,-2],[0,1,-1]),1n]]);
if(ladder(sing,true).size||ladder(sing,false).size||ladder(trip,true).size)throw Error("spin ladder");let lowered=ladder(trip,false),lnorm=[...lowered.values()].reduce((s,v)=>s+v*v,0n);if(lnorm!==2n||[...lowered.keys()].some(w=>pop(w&((1n<<14n)-1n))!==4||pop(w>>14n)!==4))throw Error("M0 lowering");let raised=ladder(lowered,true);if(raised.size!==1||raised.get([...trip.keys()][0])!==2n)throw Error("triplet representation");
// exact source printed ED decimal and directed deficit using certified triplet ray interval
let ED=-12762822785869506n,den=10n**15n,deficit=[fl((t[0]*1000n-ED)*T,den),ce((t[1]*1000n-ED)*T,den)];if(deficit.map(String).join()!=="132541206643,132541206645")throw Error("erratum");
return JSON.parse(JSON.stringify({scale:F,root:[lo,hi],poly:[poly(lo),poly(hi)],fourierOrtho:196,fourierGraph:196,primitive:true,shellLower:shell,shellUpper:shellHi,cosPolynomials:cos,M2,pairedPoly:paired,tripletPoly:triplet,freeM2:m2,paired:p,triplet:t,prior,margin,pairMargin,oldMargin,strictTripletOverPaired:p[0]-t[1],upperEndpointGain:prior-t[1],lowered:[...lowered],lnorm,deficit,primary:margin>=100000000000n,matchedPaired:pairMargin>=100000000000n,matchedOld:oldMargin>=100000000000n},(_,x)=>typeof x==="bigint"?String(x):x))
}