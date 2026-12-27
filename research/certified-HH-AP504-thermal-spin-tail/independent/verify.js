function audit(prior){
const assert=(v,m)=>{if(!v)throw Error(m)},D=10n**12n,fl=(a,b)=>a/b-(a<0n&&a%b?1n:0n),ce=(a,b)=>-fl(-a,b),gcd=(a,b)=>{if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a},R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let d=gcd(a,b);return[a/d,b/d]},A=(x,y)=>R(x[0]*y[1]+x[1]*y[0],x[1]*y[1]),M=(x,y)=>R(x[0]*y[0],x[1]*y[1]),P=(x,n)=>R(x[0]**BigInt(n),x[1]**BigInt(n)),N=x=>[-x[0],x[1]],lt=(x,y)=>x[0]*y[1]<y[0]*x[1],at=(n,k)=>{let s=R(0);for(let i=0;i<k;i++)s=A(s,R(i%2?-1:1,BigInt(2*i+1)*BigInt(n)**BigInt(2*i+1)));return s},piL=A(M(R(16),at(5,10)),M(R(-4),at(239,11))),piU=A(M(R(16),at(5,11)),M(R(-4),at(239,10)));
assert(lt(R(333,106),piL)&&lt(piU,R(355,113)),'pi');
let fact=1n,es=R(1);for(let i=1;i<=10;i++){fact*=BigInt(i);es=A(es,R(1,fact))}assert(lt(R(271828,100000),es)&&271828n**5n>100n*100000n**5n,'e');
let pas=[[1n]];for(let n=1;n<=504;n++)pas.push(Array.from({length:n+1},(_,k)=>(pas[n-1][k]||0n)+(pas[n-1][k-1]||0n)));const C=(n,k)=>pas[n][k]||0n;
function K(p){let x=R(355*p,113*504),y=R(333,106*504),u=A(A(x,M(R(-1,6),P(x,3))),M(R(1,120),P(x,5))),l=A(y,M(R(-1,6),P(y,3)));assert(l[0]>0n,'sin');return ce(4n*u[0]*l[1],u[1]*l[0])}
let out=[];
for(let e of prior.filter(x=>x.N===504)){
let U=BigInt(e.rows[0].L)-BigInt(e.rows[0].gap),G=e.g==='4'?400000000000n:BigInt(e.g),cD=5n*10n**22n,cN=G*G,uN=2n*cN-cD;
let rowAt=(m,b,key)=>{let p=252-m,L=BigInt(e.rows[m][key]),a=fl(-D*(504n*cN+BigInt(p)*(uN+4n*cD)),cD),X=BigInt(b-1)*L+a-BigInt(b)*U;if(L<=U||X<0n)return {m,pass:false,X:String(X)};let k=X/D;k=k>2000n?2000n:k;let den=271828n**k*99n**503n,num=C(504,p)**2n*100n**503n*100000n**k,cap=ce(D*num,den);return {m,pass:10n*num<=den,X:String(X),k:String(k),capScaled:String(cap>D?D:cap)}};
let cold=[];for(let b of [2,4,5,10,20,50,100])for(let key of ['old','L']){let sel=-1,prev=null;for(let m=0;m<=252;m++){let z=rowAt(m,b,key);if(z.pass){sel=m;cold.push({b,key,selected:z,predecessor:prev});break}prev=z}assert(sel>0,'cold selection');for(let m=sel+1;m<=252;m++)assert(rowAt(m,b,key).pass,'monotonic cold')}
let hot=[];for(let m of e.g==='4'?[119,120,126]:[126,148,149,150]){let p=252-m,k=K(p),r=Number(ce(k*cD,uN)),a=C(504,p),b=C(504,252),maxA=0n,maxB=1n,fail=0,worst=-1,sum=0n,denSum=0n;for(let d=0;d<=p;d++){let x=a*C(504-p,d)*C(p,d),y=b*C(252,d+r)**2n;sum+=x;if(y===0n){fail++;continue}if(10n*x>y)fail++;if(x*maxB>maxA*y){maxA=x;maxB=y;worst=d}}assert(sum===a*a,'Vandermonde');for(let d=0;d<=252;d++)denSum+=b*C(252,d)**2n;assert(denSum===b*b,'den Vandermonde');let cap=String(ce(D*maxA,maxB));hot.push({m,p,K:String(k),r,rows:p+1,fail,worst,capIfAllPass:fail?null:cap,maxSupportedRatioScaled:cap})}
out.push({g:e.g,U:String(U),cold,hot});}
return out;
}
const fs=require('fs'),crypto=require('crypto');let b=fs.readFileSync(process.argv[2]);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!=='5ae1f4c390b3cfe50304bcade5e398e491935185')throw Error('pin');console.log(JSON.stringify(audit(JSON.parse(b)),null,2));