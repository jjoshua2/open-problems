function solve(rad,ang){
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a},r=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let g=gcd(a,b);if(b<0n)g=-g;return[a/g,b/g]},p=x=>{x=String(x);if(x.includes('/'))return r(...x.split('/'));let[a,b='']=x.split('.');return r(BigInt(a+b),10n**BigInt(b.length))},A=([a,b],[c,d])=>r(a*d+b*c,b*d),S=(x,[a,b])=>A(x,[-a,b]),M=([a,b],[c,d])=>r(a*c,b*d),D=([a,b],[c,d])=>r(a*d,b*c),lt=([a,b],[c,d])=>a*d<b*c,min=(a,b)=>lt(a,b)?a:b,max=(a,b)=>lt(a,b)?b:a,z=r(0),one=r(1),str=x=>x.join('/'),fl=(a,b)=>a<0n?-((-a+b-1n)/b):a/b,ce=(a,b)=>-fl(-a,b),rd=(x,n=15)=>str(r(fl(x[0]*10n**BigInt(n),x[1]),10n**BigInt(n))),assert=(x,s)=>{if(!x)throw Error(s)};
const sc=10n**80n,I=x=>[fl(x[0]*sc,x[1]),ce(x[0]*sc,x[1])],ad=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],su=(a,b)=>ad(a,neg(b)),mu=(a,b)=>{let t=a.flatMap(x=>b.map(y=>x*y));return[fl(t.reduce((x,y)=>x<y?x:y),sc),ce(t.reduce((x,y)=>x>y?x:y),sc)]},di=(a,b)=>{if(b[0]<=0n)throw Error('den');let t=a.flatMap(x=>b.map(y=>[fl(x*sc,y),ce(x*sc,y)]));return[t.reduce((x,y)=>x<y[0]?x:y[0],t[0][0]),t.reduce((x,y)=>x>y[1]?x:y[1],t[0][1])]};
function log(x){if(x[0]===x[1])return I(z);if(lt(x,one))return neg(log(D(one,x)));let t=I(D(S(x,one),A(x,one))),t2=mu(t,t),v=t,s=I(z);for(let k=0;k<480;k++){s=ad(s,di(mu(I(r(2)),v),I(r(2*k+1))));v=mu(v,t2)}let tail=di(mu(I(r(2)),v),mu(I(r(961)),su(I(one),t2)));return[s[0],s[1]+tail[1]]}
const half=r(1,2),sq=x=>M(x,x),ln2=log(r(2)),pa=p(ang.obtuse_ground_interval[0]),pb=S(one,pa),angular=ad(mu(I(pa),log(M(r(2),pa))),mu(I(pb),log(M(r(2),pb)))),angularKL=r(angular[0],sc);
const m=S(z,p(ang.cos_ground_interval[1])),lambda=M(r(3),m),meanSimple=M(r(3,2),sq(m));
// Exploratory fixed mean-cos tilt: sinh(lambda)/lambda exact positive series upper.
let term=I(one),mgf=term,l2=I(sq(lambda));for(let k=1;k<=80;k++){term=di(mu(term,l2),I(r((2*k)*(2*k+1))));mgf=ad(mgf,term)}
let next=di(mu(term,l2),I(r(162*163))),ratio=D(sq(lambda),r(164*165));mgf[1]+=di(next,I(S(one,ratio)))[1];let meanT=S(M(lambda,m),r(log(r(mgf[1],sc))[1],sc));assert(lt(meanSimple,meanT)&&lt(angularKL,meanT),'mean stronger');
let exp=I(one),ep=I(one);for(let k=1;k<=100;k++){ep=di(mu(ep,I(lambda)),I(r(k)));exp=ad(exp,ep)}
// q_lambda=P_lambda(c<0)=exp(lambda)/(1+exp(lambda)); lower uses lower exp.
let ql=D(r(exp[0],sc),A(one,r(exp[0],sc)));assert(lt(pa,ql),'fixed lambda event nonwin');
let rows=[];
function cell(q,delta){if(delta[0]===0n)return z;let x=A(q,delta);assert(lt(z,x),'cell positive');let v=su(mu(I(x),log(D(x,q))),I(delta));return r(v[0],sc)}
for(let a of rad.rows){let cov=p(a.covariance[1]),c=max(z,S(z,cov)),lo=p(a.groundMarginal[0]),hi=p(a.groundMarginal[1]),q11=sq(hi),q00=sq(S(one,lo)),q01=lt(hi,half)?M(hi,S(one,hi)):lt(half,lo)?M(lo,S(one,lo)):r(1,4);
let pin=M(r(8),sq(c)),direct=z;
if(c[0]){direct=A(A(cell(q11,S(z,c)),cell(q00,S(z,c))),M(r(2),cell(q01,c)));assert(lt(z,direct),'radial KL')}
let radial=max(pin,direct),bestAngular=meanT,total=A(bestAngular,radial),separate=max(bestAngular,radial);
rows.push({R:a.R,covUpper:a.covariance[1],c0:str(c),referenceQmax:[q11,q00,q01].map(str),radialPinsker:rd(pin),radialKL:rd(direct),KLstrict:lt(pin,direct),radialBest:rd(radial),angularBinaryKL:rd(angularKL),angularMeanSimple:rd(meanSimple),angularMeanTilt:rd(meanT),angularOnly:rd(bestAngular),jointBinary:rd(A(angularKL,radial)),jointBest:rd(total),jointBits:rd(r(di(I(total),ln2)[0],sc)),maxSeparate:rd(separate),additiveStrict:lt(separate,total)})
}
return{angular:{p:str(pa),meanMagnitude:str(m),binaryKL:rd(angularKL),meanSimple:rd(meanSimple),meanTilt:rd(meanT),lambda:str(lambda),tiltEventProbLower:rd(ql),fixedLambdaEventNonwin:true},rows,counts:{radialStrict:rows.filter(x=>x.c0!=='0/1').length,additiveStrict:rows.filter(x=>x.additiveStrict).length,KLstrict:rows.filter(x=>x.KLstrict).length},controls:{independent:'0/1',mixed:'separable classical correlations not pure entanglement',nonspherical:'one-species radial-angular factorization unproven; additive rule not automatic',nestedRadii:'max only, no sums across radius'} }
}