function solve(F){
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a},r=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let g=gcd(a,b);if(b<0n)g=-g;return[a/g,b/g]},p=x=>{x=String(x);if(x.includes('/'))return r(...x.split('/'));let[a,b='']=x.split('.');return r(BigInt(a+b),10n**BigInt(b.length))},A=([a,b],[c,d])=>r(a*d+b*c,b*d),S=(x,[a,b])=>A(x,[-a,b]),M=([a,b],[c,d])=>r(a*c,b*d),D=([a,b],[c,d])=>r(a*d,b*c),lt=([a,b],[c,d])=>a*d<b*c,min=(a,b)=>lt(a,b)?a:b,max=(a,b)=>lt(a,b)?b:a,z=r(0),one=r(1),two=r(2),str=x=>x.join('/'),fl=(a,b)=>a<0n?-((-a+b-1n)/b):a/b,ce=(a,b)=>-fl(-a,b),rd=(x,n=15,upper=false)=>str(r((upper?ce:fl)(x[0]*10n**BigInt(n),x[1]),10n**BigInt(n))),assert=(x,s)=>{if(!x)throw Error(s)};
const sc=10n**90n,I=x=>[fl(x[0]*sc,x[1]),ce(x[0]*sc,x[1])],ad=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],su=(a,b)=>ad(a,neg(b)),mu=(a,b)=>{let t=a.flatMap(x=>b.map(y=>x*y));return[fl(t.reduce((x,y)=>x<y?x:y),sc),ce(t.reduce((x,y)=>x>y?x:y),sc)]},di=(a,b)=>{if(b[0]<=0n)throw Error('den');let t=a.flatMap(x=>b.map(y=>[fl(x*sc,y),ce(x*sc,y)]));return[t.reduce((x,y)=>x<y[0]?x:y[0],t[0][0]),t.reduce((x,y)=>x>y[1]?x:y[1],t[0][1])]},rt=x=>{let t=1n<<BigInt(Math.ceil(x.toString(2).length/2)+1);while(true){let y=(t+x/t)/2n;if(y>=t)return t;t=y}},sqrt=a=>[rt(a[0]*sc),rt(a[1]*sc)+1n];
function atan(k){let s=I(z),K=BigInt(k);for(let j=0;j<150;j++){let t=I(r(1n,BigInt(2*j+1)*K**BigInt(2*j+1)));s=ad(s,j%2?neg(t):t)}return[s[0],s[1]+I(r(1n,301n*K**301n))[1]]}
let pi=su(mu(I(r(16)),atan(5)),mu(I(r(4)),atan(239))),root=sqrt(pi);
function norm(P,beta){let c=Array(2*P.length-1).fill(z);for(let i=0;i<P.length;i++)for(let j=0;j<P.length;j++)c[i+j]=A(c[i+j],M(P[i],P[j]));let b=I(beta),mom=[di(I(one),mu(I(two),b)),di(root,mu(I(r(4)),mu(b,sqrt(b))))];for(let k=2;k<c.length;k++)mom[k]=di(mu(I(r(k)),mom[k-2]),mu(I(two),b));return c.reduce((s,x,i)=>ad(s,mu(I(x),mom[i])),I(z))}
function log(x){if(x[0]===x[1])return I(z);if(lt(x,one))return neg(log(D(one,x)));let t=I(D(S(x,one),A(x,one))),t2=mu(t,t),v=t,s=I(z);for(let k=0;k<480;k++){s=ad(s,di(mu(I(two),v),I(r(2*k+1))));v=mu(v,t2)}let tail=di(mu(I(two),v),mu(I(r(961)),su(I(one),t2)));return[s[0],s[1]+tail[1]]}
let ln2=log(two),sq=x=>M(x,x),half=r(1,2),four=r(4);
function cell(q,delta){if(delta[0]===0n)return z;let x=A(q,delta);assert(lt(z,x),'cell positive');return r(su(mu(I(x),log(D(x,q))),I(delta))[0],sc)}
let prior=JSON.parse(F.ang).rows.slice(-2),P12=JSON.parse(F.w).at(-1).p.map(p),rows=[],controls=[];
for(let a of prior){let w=p(a.omega),P=w[0]===w[1]?[one,one]:P12,err=a.fidelityError?p(a.fidelityError):z,base=p(a.entropyNatsLower),N=norm(P,D(w,two));
for(let ss of ['1/4','1/2','1','2','4']){
 let s=p(ss),bM=D(M(w,A(one,s)),A(two,s)),bT=D(M(w,A(one,s)),two);
 let m=mu(I(D(two,A(two,s))),di(norm(P,bM),N)),t=mu(I(D(one,A(one,s))),di(norm(P,bT),N)),e=I(err)[1];
 m=[m[0]-e,m[1]+e];t=[t[0]-e,t[1]+e];assert(m[0]>0n&&m[1]<sc&&t[0]>0n&&t[1]<sc,'probability');
 let lo=r(m[0],sc),hi=r(m[1],sc),cov=su(t,mu(m,m)),sign=cov[0]>0n?1:cov[1]<0n?-1:0,c0=sign? r(sign===1?cov[0]:-cov[1],sc):z,delta=M(r(sign),c0),q11=sq(hi),q00=sq(S(one,lo)),q01=lt(hi,half)?M(hi,S(one,hi)):lt(half,lo)?M(lo,S(one,lo)):r(1,4);
 let pin=M(r(8),sq(c0)),rad=sign?A(A(cell(q11,delta),cell(q00,delta)),M(two,cell(q01,S(z,delta)))):z,radBest=max(pin,rad),joint=A(base,radBest),sep=max(base,radBest);
 let freeM=D(one,A(one,s)),freeT=sq(freeM),cfM=mu(I(D(two,A(two,s))),di(norm([one],bM),norm([one],D(w,two)))),cfT=mu(I(D(one,A(one,s))),di(norm([one],bT),norm([one],D(w,two))));
 function contains(y,x){return !lt(x,r(y[0],sc))&&!lt(r(y[1],sc),x)}
 assert(contains(cfM,freeM)&&contains(cfT,freeT),'free control');
 controls.push({id:a.id,s:ss,freeM:str(freeM),freeT:str(freeT),freeCov:"0/1"});
 rows.push({id:a.id,omega:a.omega,s:ss,m:[rd(lo),rd(hi,15,true)],t:[rd(r(t[0],sc)),rd(r(t[1],sc),15,true)],cov:[rd(r(cov[0],sc)),rd(r(cov[1],sc),15,true)],sign,c0:rd(c0),referenceQmax:[q11,q00,q01].map(str),radialPinsker:rd(pin),radialKL:rd(rad),angular:str(base),radialBest:rd(radBest),maxSeparate:rd(sep),jointNats:rd(joint),jointBits:rd(r(di(I(joint),ln2)[0],sc)),radialStrict:lt(z,radBest),KLstrict:lt(pin,rad),additiveStrict:lt(sep,joint)})
}
}
return{rows,controls,counts:{strict:rows.filter(x=>x.additiveStrict).length,KLstrict:rows.filter(x=>x.KLstrict).length,nonwin:rows.filter(x=>!x.additiveStrict).length}}
}