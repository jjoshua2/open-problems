function calculate(){
const S=10n**45n;
const fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),rat=(a,b=1n)=>[fl(a*S,b),ce(a*S,b)],add=([a,b],[c,d])=>[a+c,b+d],neg=([a,b])=>[-b,-a],sub=(a,b)=>add(a,neg(b)),scale=([a,b],n)=>n>=0n?[a*n,b*n]:[b*n,a*n],div=([a,b],n)=>[fl(a,n),ce(b,n)];
function mul([a,b],[c,d]){let v=[a*c,a*d,b*c,b*d];return[fl(v.reduce((a,b)=>a<b?a:b),S),ce(v.reduce((a,b)=>a>b?a:b),S)]}
const inv=([a,b])=>{if(a<=0n)throw Error('den');return[fl(S*S,b),ce(S*S,a)]};
function atan(q){let a=[0n,0n],p=q;for(let j=0n;j<80n;j++){let t=rat(1n,(2n*j+1n)*p);a=add(a,j%2n?neg(t):t);p*=q*q}return[a[0],a[1]+rat(1n,161n*p)[1]]}
const pi=sub(scale(atan(5n),16n),scale(atan(239n),4n));
let e1=rat(1n),term=e1;for(let j=1n;j<=100n;j++){term=div(term,j);e1=add(e1,term)}term=div(term,101n);let exp1=[e1[0],e1[1]+mul(term,rat(102n,101n))[1]],em1=inv(exp1);
function lnR(p,q){let z=rat(p-q,p+q),zz=mul(z,z),t=z,s=rat(0n);for(let k=0n;k<100n;k++){s=add(s,div(t,2n*k+1n));t=mul(t,zz)}let tail=mul(div(t,201n),inv(sub(rat(1n),zz)));return scale([s[0],s[1]+tail[1]],2n)}
const ln2=lnR(2n,1n);
function lnPoint(p,q){let n=0n;while(p<q){p*=2n;n--}while(p>=2n*q){q*=2n;n++}return add(lnR(p,q),scale(ln2,n))}
const log=([l,h])=>[lnPoint(l,S)[0],lnPoint(h,S)[1]],entropy=sub(ln2,log(sub(rat(1n),em1))),kin=scale(inv(pi),2n);
const cases=[
{g:".5",a:rat(1n,4n),C:rat(-699219772368n,10n**12n),U:rat(-7174376099n,10n**10n),s:rat(-700n,1000n),u:rat(-7174n,10000n),beta:80n},
{g:"1.5",a:rat(9n,4n),C:rat(-1336327045060n,10n**12n),U:rat(-1390043092n,10n**9n),s:rat(-1337n,1000n),u:rat(-1390n,1000n),beta:32n},
{g:"2",a:rat(4n),C:rat(-2123048302726n,10n**12n),U:rat(-2140975128n,10n**9n),s:rat(-2124n,1000n),u:rat(-21409n,10000n),beta:110n}
];
let rows=cases.map(z=>{let b=add(div(z.a,2n),rat(708n,1000n)),dreamMargin=sub(scale(sub(z.s,z.u),z.beta),add(add(b,z.s),rat(7n,6n))),A=add(add(div(z.a,2n),kin),entropy),den=add(A,z.C),threshold=mul(sub(z.C,z.U),inv(den));return {...z,dreamMargin,A,threshold}});
const s=rat(-97n,72n),u=rat(-1363805n,1000000n),a=rat(9n,4n);
const finite=[];
for(let [k,h]of [[rat(708n,1000n),rat(7n,6n)],[rat(654n,1000n),rat(7n,6n)],[rat(654n,1000n),entropy]]){let b=add(div(a,2n),k),den=add(add(b,h),s),delta=sub(s,u),threshold=mul(delta,inv(den));finite.push({k,h,den,delta,threshold,marginAtBeta100:sub(scale(delta,100n),den),marginAtT104:sub(delta,mul(rat(104n,10000n),den))})}
return JSON.parse(JSON.stringify({S,pi,em1,entropy,kin,rows,finite},(_,v)=>typeof v==='bigint'?String(v):v))
}
console.log(JSON.stringify(calculate(),null,2));
