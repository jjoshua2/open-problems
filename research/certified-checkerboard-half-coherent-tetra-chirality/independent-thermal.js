function thermal(R){
const A=(v)=>{if(!v)throw Error("arithmetic mismatch")},Q=10n**40n,ceil=(n,d)=>n/d+(n%d>0n?1n:0n),floor=(n,d)=>n/d-(n%d<0n?1n:0n);
function expneg(n,d){let t=Q,S=Q;for(let k=1n;k<=100n;k++){t=floor(t*n,d*k);S+=t}return ceil(Q*Q,S)}
function logup(x){let k=0n;while(x>=2n*Q){x=ceil(x,2n);k++}function L(z){let p=z,s=0n,zz=ceil(z*z,Q);for(let j=0n;j<60n;j++){s+=ceil(p,2n*j+1n);p=ceil(p*zz,Q)}return 2n*(s+ceil(p*Q,121n*(Q-zz)))}return L(ceil((x-Q)*Q,x+Q))+k*L(ceil(Q,3n))}
let a=ceil(225n*Q/100n+logup(2n*Q+9n*expneg(3n,2n)+5n*expneg(9n,2n)),4n);A(a<913025n*Q/1000000n);
let a6=[];for(let z of [2,4,6,8]){let u=ceil(3n*Q/2n+logup(2n*Q+3n*expneg(1n,1n)+6n*expneg(BigInt(1+z),1n)+5n*expneg(3n,1n)),4n);a6.push(ceil(u*1000000n,Q));}A(a6.every((x,i)=>x===BigInt(R.conditional.params[i].A6)));
let U=-510783873n, checks=0;
for(let r of R.arithmetic.macro){A(BigInt(r.cap9)===ceil(U-1000n*BigInt(r.l),8n));checks++;for(let t of r.thermal){let c=ceil(U-1000n*BigInt(r.l)+700000n*BigInt(t.T_milli),8n);A(BigInt(t.cap9)===(c<1000n*BigInt(r.geometry)?c:1000n*BigInt(r.geometry)));checks++;}}
for(let r of R.arithmetic.local){A(BigInt(r.floor12)===floor((1000n*BigInt(r.l)-U)*1000n,BigInt(r.a)));A(BigInt(r.rank6Floor12)===floor((1000n*BigInt(r.l)-U)*16000n,BigInt(r.a)));checks+=2;for(let t of r.thermal){let v=floor((1000n*BigInt(r.l)-U-700000n*BigInt(t.T_milli))*1000n,BigInt(r.a));v=v>0n?v:0n;A(v===BigInt(t.floor12)&&16n*v===BigInt(t.rank6Floor12));checks++;}}
for(let r of R.entropy.rows){let t=BigInt(r.T_milli),n=(U+913025n*t)*4000n,d=4000n-3n*t,tr=U+700000n*t;if(n>tr*d){n=tr;d=1n}A(ceil(n*1000n,d)===BigInt(r.eUpper12));checks++;for(let [i,c] of r.caps.entries()){let j=R.arithmetic.macro[i],v=ceil(n-1000n*BigInt(j.l)*d,8n*d),g=1000n*BigInt(j.geometry);A(BigInt(c.cap9)===(v<g?v:g));checks++}for(let [i,c] of r.locals.entries()){let j=R.arithmetic.local[i],v=floor((1000n*BigInt(j.l)*d-n)*1000n,BigInt(j.a)*d);v=v>0n?v:0n;A(v===BigInt(c.floor12)&&16n*v===BigInt(c.rank6Floor12));checks++}}
for(let r of R.conditional.rows){let t=BigInt(r.T_1e4),f=20000n-t,best=0n;for(let [i,c] of r.rows.entries()){let n=f*(-474346000n)-2n*t*a6[i]*1000n-U*20000n,d=f*68n+8n*t*BigInt(c.z),v=floor(n*1000n,d);v=v>0n?v:0n;A(v===BigInt(c.p12)&&16n*v===BigInt(c.rank6Floor12));if(v>best)best=v;checks++}A(best===BigInt(r.best.p12));}
return {aUpper40:String(a),a6:a6.map(String),checks,endpoint:R.conditional.rows.filter(r=>[827,828].includes(r.T_1e4)).map(r=>r.best)};
}
