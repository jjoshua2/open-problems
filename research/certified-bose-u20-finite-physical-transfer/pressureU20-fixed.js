function pressureU20(rows,newFull,anchor){
const B=10n**48n,O=10n**12n,A=(x,m)=>{if(!x)throw Error(m)},F=(n,d)=>{A(d>0n,'den');return n>=0n?n/d:-((-n+d-1n)/d)},C=(n,d)=>-F(-n,d),ml=(a,b)=>F(a*b,B),mu=(a,b)=>C(a*b,B),dl=(a,b)=>F(a*B,b),du=(a,b)=>C(a*B,b),mx=(a,b)=>a>b?a:b,mn=(a,b)=>a<b?a:b;
function fx(x,up=false){let [a,b='1']=String(x).split('/');return (up?C:F)(BigInt(a)*B,BigInt(b))}
function ex(x){if(x<0n){let [l,u]=ex(-x);return[dl(B,u),du(B,l)]}let j=0,a=x,b=x;while(b>B){a=F(a,2n);b=C(b,2n);j++}let l=B,u=B,tl=B,tu=B;for(let k=1n;k<=60n;k++){tl=F(tl*a,B*k);tu=C(tu*b,B*k);l+=tl;u+=tu}u+=2n*C(tu*b,B*61n);while(j--){l=ml(l,l);u=mu(u,u)}return[l,u]}
function log1(x){A(x>=B&&x<=2n*B,'log domain');let a=dl(x-B,x+B),b=du(x-B,x+B),aa=ml(a,a),bb=mu(b,b),l=0n,u=0n,tl=a,tu=b;for(let k=1n;k<=111n;k+=2n){l+=F(tl,k);u+=C(tu,k);tl=ml(tl,aa);tu=mu(tu,bb)}return[2n*l,2n*(u+du(tu,113n*(B-bb)))]}const L2=log1(2n*B);
function log(x){A(x>=B,'positive log');let l=x,u=x,k=0n;while(u>2n*B){l=F(l,2n);u=C(u,2n);k++}return[log1(l)[0]+k*L2[0],log1(u)[1]+k*L2[1]]}
const N=100,U=20n*B,Up=fx(anchor,true),id='BoseHubbard/square_100_P_b100_U20';
let pc=[];for(const r of rows.filter(x=>x.id===id)){let T=fx(r.T),energy=Array.from({length:N},(_,p)=>U*BigInt(p)-mn(12n*BigInt(p),4n*BigInt(N))*B),emin=energy.reduce(mn),w=Array.from({length:N},(_,m)=>ex(-dl(U*BigInt(m*(m-1)/2),T))[1]),bin=[1n];for(let p=1;p<N;p++)bin.push(bin[p-1]*BigInt(N-p+1)/BigInt(p));
let v=[B],Z=0n;let checks=0;for(let occupied=1;occupied<=N;occupied++){let p=N-occupied,next=Array(p+1).fill(0n);for(let j=0;j<=p;j++){for(let m=0;m<=j;m++)if(j-m<v.length){next[j]+=mu(v[j-m],w[m]);checks++}}// initial empty sites DP length must include p at occupied=1; later max shrinks.
let e=energy[p]-emin;Z+=bin[p]*mu(next[p],ex(-dl(e,T))[1]);v=next}
let fl=F(emin-mu(T,log(Z)[1]),BigInt(N)),k=mx(0n,fl-Up),old=fx(r.k_cross_lower),d=fx(r.d_upper,true);pc.push({id,T:r.T,N,U:'20',auxUpper:anchor,scaledPartitionUpper:String(Z),emin:String(emin),FpresLower:String(F(fl*O,B)),KcrossLower:String(F(k*O,B)),priorKcross:r.k_cross_lower,strict:k>old,positive:k>0n,checks,oldD:r.d_upper})}
return pc}

if(typeof require!=='undefined'&&require.main===module){
 const fs=require('fs');
 if(process.argv.length!==5)throw Error('usage: node pressureU20.js rows.json full.json ANCHOR_RATIONAL');
 const x=JSON.parse(fs.readFileSync(process.argv[2],'utf8')),f=JSON.parse(fs.readFileSync(process.argv[3],'utf8')),anchor=process.argv[4];
 if(!['-154145403193/500000000000','-518936507/1953125000'].includes(anchor))throw Error('unknown frozen U20 anchor');
 const rr=x.rows||x;
 if(!Array.isArray(rr))throw Error('rows array required');
 console.log(JSON.stringify(pressureU20(rr,f,anchor),null,2));
}
