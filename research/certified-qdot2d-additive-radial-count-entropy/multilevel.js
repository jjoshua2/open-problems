function solve(F){
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a},r=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let g=gcd(a,b);if(b<0n)g=-g;return[a/g,b/g]},p=x=>{x=String(x);if(x.includes('/'))return r(...x.split('/'));let[a,b='']=x.split('.');return r(BigInt(a+b),10n**BigInt(b.length))},A=([a,b],[c,d])=>r(a*d+b*c,b*d),S=(x,[a,b])=>A(x,[-a,b]),M=([a,b],[c,d])=>r(a*c,b*d),D=([a,b],[c,d])=>r(a*d,b*c),lt=([a,b],[c,d])=>a*d<b*c,min=(a,b)=>lt(a,b)?a:b,max=(a,b)=>lt(a,b)?b:a,z=r(0),one=r(1),two=r(2),str=x=>x.join('/'),fl=(a,b)=>a<0n?-((-a+b-1n)/b):a/b,ce=(a,b)=>-fl(-a,b),rd=(x,n=15,upper=false)=>str(r((upper?ce:fl)(x[0]*10n**BigInt(n),x[1]),10n**BigInt(n))),assert=(x,s)=>{if(!x)throw Error(s)};
const sc=10n**90n,I=x=>[fl(x[0]*sc,x[1]),ce(x[0]*sc,x[1])],ad=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],su=(a,b)=>ad(a,neg(b)),mu=(a,b)=>{let t=a.flatMap(x=>b.map(y=>x*y));return[fl(t.reduce((x,y)=>x<y?x:y),sc),ce(t.reduce((x,y)=>x>y?x:y),sc)]},di=(a,b)=>{if(b[0]<=0n)throw Error('den');let t=a.flatMap(x=>b.map(y=>[fl(x*sc,y),ce(x*sc,y)]));return[t.reduce((x,y)=>x<y[0]?x:y[0],t[0][0]),t.reduce((x,y)=>x>y[1]?x:y[1],t[0][1])]},rt=x=>{let t=1n<<BigInt(Math.ceil(x.toString(2).length/2)+1);while(true){let y=(t+x/t)/2n;if(y>=t)return t;t=y}},sqrt=a=>[rt(a[0]*sc),rt(a[1]*sc)+1n];
function atan(k){let s=I(z),K=BigInt(k);for(let j=0;j<150;j++){let t=I(r(1n,BigInt(2*j+1)*K**BigInt(2*j+1)));s=ad(s,j%2?neg(t):t)}return[s[0],s[1]+I(r(1n,301n*K**301n))[1]]}
let pi=su(mu(I(r(16)),atan(5)),mu(I(r(4)),atan(239))),root=sqrt(pi);
function norm(P,beta){let c=Array(2*P.length-1).fill(z);for(let i=0;i<P.length;i++)for(let j=0;j<P.length;j++)c[i+j]=A(c[i+j],M(P[i],P[j]));let b=I(beta),mom=[di(I(one),mu(I(two),b)),di(root,mu(I(r(4)),mu(b,sqrt(b))))];for(let k=2;k<c.length;k++)mom[k]=di(mu(I(r(k)),mom[k-2]),mu(I(two),b));return c.reduce((s,x,i)=>ad(s,mu(I(x),mom[i])),I(z))}
function log(x){if(x[0]===x[1])return I(z);if(lt(x,one))return neg(log(D(one,x)));let t=I(D(S(x,one),A(x,one))),t2=mu(t,t),v=t,s=I(z);for(let k=0;k<480;k++){s=ad(s,di(mu(I(two),v),I(r(2*k+1))));v=mu(v,t2)}let tail=di(mu(I(two),v),mu(I(r(961)),su(I(one),t2)));return[s[0],s[1]+tail[1]]}
let ln2=log(two),sq=x=>M(x,x),half=r(1,2),four=r(4);
function cell(q,delta){if(delta[0]===0n)return z;let x=A(q,delta);assert(lt(z,x),'cell positive');return r(su(mu(I(x),log(D(x,q))),I(delta))[0],sc)}

function bin(n,k){let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a}
function coeff(n,k){let out=Array(n+1).fill(0n);for(let j=0;j<=n-k;j++)out[k+j]=bin(n,k)*bin(n-k,j)*(j%2?-1n:1n);return out}
let prior=JSON.parse(F.ang).rows.slice(-2),P12=JSON.parse(F.w).at(-1).p.map(p),rows=[];
for(let a of prior){let w=p(a.omega),P=w[0]===w[1]?[one,one]:P12,err=a.fidelityError?p(a.fidelityError):z,base=p(a.entropyNatsLower),N=norm(P,D(w,two)),e=I(err)[1],alpha=M(two,w),s=two;
 // E f_up^i f_down^j with a=i*sω,b=j*sω. Exact COM completion of square.
 function moment(i,j,free=false){let u=M(M(r(i),s),w),v=M(M(r(j),s),w),sum=A(u,v),den=A(alpha,sum),beta=A(D(w,two),D(A(M(alpha,sum),M(four,M(u,v))),M(four,den))),Q=free?[one]:P,nn=free?norm(Q,D(w,two)):N;return mu(I(D(alpha,den)),di(norm(Q,beta),nn))}
 let C=Array.from({length:7},(_,i)=>Array.from({length:7},(_,j)=>moment(i,j)));let free=0;
 for(let i=0;i<=6;i++)for(let j=0;j<=6;j++){let target=D(one,M(A(one,M(r(i),s)),A(one,M(r(j),s)))),t=moment(i,j,true);assert(!lt(target,r(t[0],sc))&&!lt(r(t[1],sc),target),'free moment');free++}
 for(let n of [2,3,4,6]){
 let coef=Array.from({length:n+1},(_,k)=>coeff(n,k)),m=[],joint=[],sum=I(z),signs={positive:0,negative:0,unknown:0},kl=z,l1=z,cells=[];
 for(let k=0;k<=n;k++){let x=coef[k].reduce((t,a,i)=>ad(t,mu(I(r(a)),C[i][0])),I(z));m.push([x[0]-e,x[1]+e])}
 for(let k=0;k<=n;k++){joint[k]=[];for(let l=0;l<=n;l++){let x=I(z);for(let i=0;i<=n;i++)for(let j=0;j<=n;j++)if(coef[k][i]&&coef[l][j])x=ad(x,mu(I(r(coef[k][i]*coef[l][j])),C[i][j]));sum=ad(sum,x);joint[k][l]=[x[0]-e,x[1]+e]}}
 assert(sum[0]<=sc&&sum[1]>=sc,'trial mass');assert(m.every(t=>t[0]>0n&&t[1]<sc)&&joint.every(a=>a.every(t=>t[0]>0n&&t[1]<sc)),'positive cells');
 for(let k=0;k<=n;k++)for(let l=0;l<=n;l++){let q=mu(m[k],m[l]),delta=su(joint[k][l],q),sign=delta[0]>0n?1:delta[1]<0n?-1:0,c0=sign?r(sign===1?delta[0]:-delta[1],sc):z,Q=r(q[1],sc);signs[sign===1?'positive':sign===-1?'negative':'unknown']++;let v=sign?cell(Q,M(r(sign),c0)):z;kl=A(kl,v);l1=A(l1,c0);cells.push({k,l,P:joint[k][l].map((x,i)=>rd(r(x,sc),15,i===1)),Q:q.map((x,i)=>rd(r(x,sc),15,i===1)),delta:delta.map((x,i)=>rd(r(x,sc),15,i===1)),sign,c0:rd(c0),KL:rd(v)})}
 let pin=D(sq(l1),two),rad=max(pin,kl),total=A(base,rad);let binary=p(F.binary.rows.find(x=>x.id===a.id&&x.s==='2').radialBest);
 rows.push({id:a.id,n,s:'2',cells,signs,radialKL:rd(kl),radialPinsker:rd(pin),radialBest:rd(rad),binaryComparator:str(binary),strictOverBinary:lt(binary,rad),jointNats:rd(total),jointBits:rd(r(di(I(total),ln2)[0],sc)),freeMomentControls:free,angular:str(base)})
 }
}
return{rows,strict:rows.filter(x=>x.strictOverBinary).length,nonwin:rows.filter(x=>!x.strictOverBinary).length}
}