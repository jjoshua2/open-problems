function verify(W,A,H,source){
const gcd=(a,b)=>{a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a||1n},lcm=(a,b)=>a/gcd(a,b)*b;
const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let d=gcd(a,b);return[a/d,b/d]},P=s=>{let[a,b]=String(s).split('/');if(b)return Q(a,b);if(a.includes('.')){let f=a.startsWith('-')?-1n:1n;a=a.replace('-','');let[c,d]=a.split('.');return Q(f*BigInt(c+d),10n**BigInt(d.length))}return Q(a)};
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],min=(a,b)=>cmp(a,b)<0n?a:b,max=(a,b)=>cmp(a,b)>0n?a:b,fmt=a=>a.join('/');
const Z=Q(0),O=Q(1),asrt=(x,m)=>{if(!x)throw Error(m||'assert')},G=10n**60n;
const fl=(a,D=G)=>{let n=a[0]*D,b=a[1];return Q(n>=0n?n/b:-((-n+b-1n)/b),D)},ce=(a,D=G)=>neg(fl(neg(a),D));
function expNeg(x){let m=Number((x[0]+x[1]-1n)/x[1]);m=Math.max(1,m);let y=div(x,Q(m)),t=O,s=O;for(let j=1;j<=85;j++){t=div(mul(t,y),Q(j));s=add(s,t)}let upper=add(s,mul(div(mul(t,y),Q(86)),Q(87,86))),lo=fl(div(O,upper)),hi=ce(div(O,s)),l=O,h=O;for(let j=0;j<m;j++){l=fl(mul(l,lo));h=ce(mul(h,hi))}return[l,h]}
const fac=[1n];for(let i=1;i<=100;i++)fac.push(fac[i-1]*BigInt(i));const bin=(n,k)=>fac[n]/(fac[k]*fac[n-k]);
const inc=(map,k,a)=>map.set(k,(map.get(k)||0n)+a),k3=(i,j,k)=>i+64*j+4096*k,dec=x=>[x%64,(x>>6)%64,x>>12],k2=(i,j)=>i+64*j,dec2=x=>[x%64,x>>6];
let coeff=W.trials[0].coefficients;asrt(W.trials.length===1&&W.trials[0].zeta==='5/2');let L=1n;for(let [i,j,k,c]of coeff)L=lcm(L,P(c)[1]);let poly=coeff.map(([i,j,k,c])=>[i,2*j,k,P(c)[0]*(L/P(c)[1])]);
let sq=new Map;for(let[i,j,k,c]of poly)for(let[a,b,d,e]of poly)inc(sq,k3(i+a,j+b,k+d),c*e);
let dpoly=new Map;for(let[key,c]of sq){let[i,j,k]=dec(key);inc(dpoly,k3(i+2,j,k+1),c);inc(dpoly,k3(i,j+2,k+1),-c)}
// D'=4D, same common L^2 scaling. In b,c ordered coordinates, prior scaled measure dt ds du with parity and 1/4 cancels Jacobian.
let den=1n;for(let[key,c]of dpoly){let[i,j,k]=dec(key);if(c)den=lcm(den,BigInt(k+1))}
let B=new Map;for(let[key,a]of dpoly){if(!a)continue;let[i,j,k]=dec(key),v=a*(den/BigInt(k+1));for(let l=0;l<=i+k+1;l++)inc(B,k2(l,i+k+1-l+j),v*bin(i+k+1,l)*2n**BigInt(l));for(let l=0;l<=i;l++)inc(B,k2(l,i-l+j+k+1),-v*bin(i,l)*2n**BigInt(l));}
let bterms=[...B].filter(([k,v])=>v).map(([k,v])=>[...dec2(k),v]);const gamma=(i,rate)=>Q(fac[i],BigInt(rate)**BigInt(i+1));
let N=Z;for(let[i,j,v]of bterms)N=add(N,mul(Q(v),mul(gamma(i,10),gamma(j,5))));
asrt(cmp(N,Z)>0n&&cmp(div(N,Q(4n*L*L*den)),P(W.norm))===0n,'norm exactly equals old');
const E=P(W.rayleigh),E1=Q(-5,2),Ll=P(A.lower),err=P(H.trace_distance_upper);asrt(cmp(E,E1)<0n&&cmp(Ll,E)<=0n&&cmp(mul(err,err),div(sub(E,Ll),sub(E1,Ll)))>=0n);
asrt(source.pin===source.live&&source.pin==='2c7361465083b2f452f5d00c21baf45e96df6a99');let o=JSON.parse(source.raw);asrt(o.instance_id==='Atom/He_q0_s0_none'&&o.params.Z===2&&o.params.N_up===1&&o.params.N_dn===1&&o.params.basis==='none');
function polyEval(a,x){let s=Z;for(let i=a.length-1;i>=0;i--)s=add(mul(s,x),a[i]);return s}
function series(i,x){let t=O,s=O;for(let k=1;k<=i;k++){t=div(mul(t,x),Q(k));s=add(s,t)}return s}
function ivLin(a,b,q){let [lo,hi]=q,al=mul(a,cmp(a,Z)>=0n?lo:hi),ah=mul(a,cmp(a,Z)>=0n?hi:lo),q2=[mul(lo,lo),mul(hi,hi)],bl=mul(b,cmp(b,Z)>=0n?q2[0]:q2[1]),bh=mul(b,cmp(b,Z)>=0n?q2[1]:q2[0]);return[add(al,bl),add(ah,bh)]}
function coefficients(bterms,N,R){let r5=mul(Q(5),R),r10=mul(Q(10),R),minCoef=Z,midPoly=Array.from({length:64},()=>Z);
for(let[i,j,v]of bterms){let c=mul(Q(v),gamma(j,5));minCoef=add(minCoef,mul(mul(c,gamma(i,10)),series(i,r10)));
 // integral c>=R-b contributes e^-5(R-b) times gamma(j,5) Σ_{k<=j}(5(R-b))^k/k!. Expand (R-b)^k exactly.
 for(let k=0;k<=j;k++){let base=mul(c,Q(5n**BigInt(k),fac[k]));for(let l=0;l<=k;l++){let term=mul(base,mul(Q((l%2?-1n:1n)*bin(k,l)),pow(R,k-l)));midPoly[i+l]=add(midPoly[i+l],term)}}
}
let maxA=Z,maxB=minCoef;for(let i=0;i<midPoly.length;i++){if(!midPoly[i][0])continue;let t=mul(midPoly[i],gamma(i,5));maxA=add(maxA,t);maxB=sub(maxB,mul(t,series(i,r5)))}
return [div(minCoef,N),div(maxA,N),div(maxB,N)];}
let product=[[4,0,8n],[3,1,16n],[2,2,8n]],PN=Z;for(let[i,j,v]of product)PN=add(PN,mul(Q(v),mul(gamma(i,10),gamma(j,5))));let rows=[];
for(let R0 of ['1/4','1/2','3/4','1','5/4','3/2','2','5/2','3','4']){let R=P(R0),r5=mul(Q(5),R),exp=expNeg(r5),[minCoef,maxA,maxB]=coefficients(bterms,N,R),[pm,pa,pb]=coefficients(product,PN,R),pS=series(2,r5);asrt(cmp(pm,mul(pS,pS))===0n&&cmp(pa,mul(Q(2),pS))===0n&&cmp(pb,neg(mul(pS,pS)))===0n,'independent product exact');
let outside=ivLin(Z,minCoef,exp),atLeastOneOutside=ivLin(maxA,maxB,exp);
let inside=[sub(O,atLeastOneOutside[1]),sub(O,atLeastOneOutside[0])],mixed=[sub(atLeastOneOutside[0],outside[1]),sub(atLeastOneOutside[1],outside[0])],marg=[sub(O,div(add(outside[1],atLeastOneOutside[1]),Q(2))),sub(O,div(add(outside[0],atLeastOneOutside[0]),Q(2)))];
let widen=iv=>[max(Z,sub(iv[0],err)),min(O,add(iv[1],err))],I=widen(inside),M=widen(marg),J=widen(mixed),O2=widen(outside);
let cov=[sub(I[0],mul(M[1],M[1])),sub(I[1],mul(M[0],M[0]))],strict=cmp(cov[1],Z)<0n,positive=cmp(cov[0],Z)>0n;
let box=iv=>[fmt(fl(iv[0],10n**12n)),fmt(ce(iv[1],10n**12n))];rows.push({R:R0,trialInside:box(inside),trialMixed:box(mixed),trialMarginal:box(marg),groundInside:box(I),groundOutside:box(O2),groundMixed:box(J),groundMarginal:box(M),covariance:box(cov),strictNegative:strict,strictPositive:positive,conditionalGapLower:strict?fmt(fl(mul(Q(-4),cov[1]),10n**12n)):null,coefs:[fmt(minCoef),fmt(maxA),fmt(maxB)]});
}
return {N:fmt(div(N,Q(4n*L*L*den))),squaredTerms:sq.size,orderedTerms:bterms.length,traceDistance:fmt(err),rows};
}
if(typeof require!=='undefined'&&require.main===module){const fs=require('fs');console.log(JSON.stringify(verify(...process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')))),null,2))}
