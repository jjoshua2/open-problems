function independent(T,G,H,I,R,S,expected){
const abs=x=>x<0n?-x:x; function gcd(a,b){a=abs(a);while(b)[a,b]=[b,a%b];return a||1n}
function q(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}if(!d)throw Error("denom");let g=gcd(n,d);return[n/g,d/g]}
function p(v){let s=String(v);if(s.includes('/'))return q(...s.split('/'));if(s.includes('.')){let neg=s.startsWith('-');s=s.replace('-','');let[a,b]=s.split('.');return q((neg?-1n:1n)*BigInt(a+b),10n**BigInt(b.length))}return q(s)}
let zero=q(0),one=q(1),D=10n**64n,E=10n**12n;
const add=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>add(a,q(-b[0],b[1])),mul=(a,b)=>q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],max=(a,b)=>cmp(a,b)>0n?a:b,min=(a,b)=>cmp(a,b)<0n?a:b,pow=(a,n)=>q(a[0]**BigInt(n),a[1]**BigInt(n)),str=a=>a[1]===1n?String(a[0]):a.join('/');
function grid(a,d=D){let n=a[0]*d;let k=n/a[1];if(n<0n&&n%a[1])k--;return[q(k,d),q(k+(n%a[1]!==0n?1n:0n),d)]}
const low=(a,d=D)=>grid(a,d)[0],high=(a,d=D)=>grid(a,d)[1],clamp=a=>max(zero,min(one,a));function assert(x,m){if(!x)throw Error(m)}
function expminus(x){assert(cmp(x,zero)>=0n,"negative x");let k=0;while(cmp(x,one)>0n){x=div(x,q(2));k++}
let t=one,s=one,l,h;for(let j=1;j<=80;j++){t=div(mul(t,x),q(j));s=j%2?sub(s,t):add(s,t);if(j===79)l=low(s);if(j===80)h=high(s)}
for(let j=0;j<k;j++){l=low(mul(l,l));h=high(mul(h,h))}return[l,h]}
function sf(a,x){let s=one,t=one;for(let j=1;j<a;j++){t=mul(t,div(x,q(j)));s=add(s,t)}return expminus(x).map((v,i)=>i?high(mul(v,s)):low(mul(v,s)))}
function shell(n){let b=0,k=1;while(n){let c=Math.min(n,k);b+=k*c;n-=c;k++}return b}
function choose(n,k){let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a}
function excCheck(z,n1,n2){let Q=expminus(q(z))[1],R=30,F1=shell(n1),F2=shell(n2);
function counts(n,F){let M=F+R,A=Array.from({length:n+1},()=>Array(M+1).fill(0n));A[0][0]=1n;
for(let l=1;l<=M;l++){let B=A.map(r=>r.slice());for(let k=0;k<=n;k++)for(let j=0;j<=M;j++)if(A[k][j])for(let h=1;h<=Math.min(n-k,l);h++)if(j+l*h<=M)B[k+h][j+l*h]+=A[k][j]*choose(l,h);A=B}
return A[n].slice(F)}
let a=counts(n1,F1),b=counts(n2,F2),num=zero;
for(let r=1;r<=R;r++){let c=0n;for(let j=0;j<=r;j++)c+=a[j]*b[r-j];num=add(num,mul(q(BigInt(r)*c),pow(Q,r)))}
let cap=q(2n**BigInt(F1+F2+n1+n2),choose(n1,n1)*Array.from({length:n1},(_,i)=>BigInt(i+1)).reduce((x,y)=>x*y,1n)*Array.from({length:n2},(_,i)=>BigInt(i+1)).reduce((x,y)=>x*y,1n));
assert(cmp(mul(q(R+2,R+1),mul(q(2),Q)),one)<0n,"tail monotone");num=add(num,mul(cap,mul(q(R+1),pow(mul(q(2),Q),R+1))));return div(num,q(a[0]*b[0]))}
let counts={joint:0,conditional:0,reverse:0,marginal:0,rows:0,strictNew:0},detail=[],excAudit=[];
for(let j=0;j<T.length;j++){let row=T[j],e=expected[j],spec=I.targets.find(x=>x.id===row.id),N=spec.n,A=shell(spec.a)+shell(spec.b)-1;assert(A===row.A&&A===e.A&&e.id===row.id&&e.z===row.z,"shell/matching");
let c=q(1,N-1),Y=one,exc=p(row.exc_upper),AU=one;
if(row.z==="ground"){let r=G.find(x=>x.id===row.id);if(r)AU=p(r.upper)}else{let tr=R.thermal.find(x=>x.id===row.id&&String(x.betaomega)===row.z),dr=H.find(x=>x.id===row.id&&x.z===row.z);let yy=expminus(q(row.z)),co=div(add(one,yy[1]),sub(one,yy[1]));Y=p(tr.COM_y[1]);assert(cmp(co,Y)<=0n,"COM cap");AU=p(dr.collective_event[1]);let ee=excCheck(row.z,spec.a,spec.b);assert(cmp(ee,exc)<=0n,"free exc cap");excAudit.push({z:row.z,id:row.id,independent: str(high(ee,10n**18n)),given:row.exc_upper})}
let f=pow(q(N-1,N),A),alo=clamp(sub(sub(one,f),exc)),ahi=clamp(add(sub(one,f),exc));assert(cmp(alo,zero)>0n,"A denominator");
function same(v,a,label){assert(cmp(p(v),a)===0n,label)}
same(e.actual_A_upper,AU,"actual A");same(e.free_A_interval[0],low(alo,E),"free A low");same(e.free_A_interval[1],high(ahi,E),"free A high");
for(let k=0;k<row.cases.length;k++){let t=row.cases[k],v=e.cases[k],x=p(t.Y_cut),L=p(t.actual_lower),cx=mul(div(c,Y),x);assert(cmp(cx,one)>=0n&&cmp(x,mul(q(A),p(t.ratio)))===0n,"cx/radius");let a=sf(A,x),b=sf(A,mul(add(one,c),x)),jl=clamp(sub(sub(a[0],mul(f,b[1])),exc)),jh=clamp(add(sub(a[1],mul(f,b[0])),exc)),C=clamp(div(L,AU)),CL=clamp(div(jl,ahi)),CH=clamp(div(jh,alo)),bl=clamp(sub(a[0],exc)),rh=cmp(bl,zero)>0n?clamp(div(jh,bl)):one,rl=cmp(L,zero)>0n?sub(one,expminus(cx)[1]):null;
same(v.actual_joint_lower,low(L,E),"joint L");same(v.free_joint_upper,high(jh,E),"joint U");same(v.actual_B_given_A_lower,low(C,E),"cond L");same(v.free_B_given_A[0],low(CL,E),"cond free low");same(v.free_B_given_A[1],high(CH,E),"cond free high");same(v.free_A_given_B_upper,high(rh,E),"reverse U");if(rl===null)assert(v.actual_A_given_B_lower===null,"null");else same(v.actual_A_given_B_lower,low(rl,E),"reverse L");
let J=cmp(L,jh)>0n,B=cmp(C,CH)>0n,V=rl!==null&&cmp(rl,rh)>0n;assert(J===v.joint_strict&&B===v.conditional_strict&&V===v.reverse_conditional_strict&&v.marginal_tail_strict===t.strict,"flags");same(v.joint_gain,low(max(zero,sub(L,jh)),E),"joint gain");same(v.conditional_gain,low(max(zero,sub(C,CH)),E),"cond gain");
counts.rows++;counts.joint+=+J;counts.conditional+=+B;counts.reverse+=+V;counts.marginal+=+t.strict;counts.strictNew+=+(J&&!t.strict);detail.push({id:row.id,z:row.z,x:t.Y_cut,cxFloor:str(low(cx,E)),joint:J,conditional:B,reverse:V,marginal:t.strict})}
}
return {counts,detail,excAudit}}
if(typeof require!=="undefined"&&require.main===module){const fs=require("fs");console.log(JSON.stringify(independent(...process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,"utf8")))),null,2))}
