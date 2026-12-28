const fs=require('fs');const input=fs.readFileSync(process.argv[2],'utf8');const run=input=>{
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a},R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]},A=(x,y)=>R(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),M=(x,y)=>R(x[0]*y[0],x[1]*y[1]),V=(x,y)=>R(x[0]*y[1],x[1]*y[0]),N=x=>[-x[0],x[1]],str=x=>x.join('/'),num=x=>Number(x[0])/Number(x[1]),cmp=(x,y)=>x[0]*y[1]-y[0]*x[1];
let fact=[1n];for(let i=1;i<=200;i++)fact.push(fact.at(-1)*BigInt(i));const T=10n**12n,F=10n**18n,S=10n**60n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),cl=(a,b)=>-fl(-a,b),tick=(x,up=false)=>String((up?cl:fl)(x[0]*F,x[1]));
const pow=(x,n)=>R(x[0]**BigInt(n),x[1]**BigInt(n)),sum=a=>a.reduce(A,R(0));
function expNeg(n){let x=R(n),s=sum(Array.from({length:120},(_,k)=>V(pow(x,k),R(fact[k])))),tail=V(V(pow(x,120),R(fact[120])),A(R(1),N(V(x,R(121)))));return [V(R(1),A(s,tail)),V(R(1),s)]}
function isqrt(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
function rootUp(x){let q=isqrt(x[0]*F*F/x[1]);return R(q*q*x[1]===x[0]*F*F?q:q+1n,F)}
const p=[R(5,16),R(5,8),R(1,2),R(1,6)];
const gamma=(n,a)=>M(R(fact[n],2n**BigInt(n+1)),sum(Array.from({length:n+1},(_,k)=>R(BigInt(2*a)**BigInt(k),fact[k]))));
const norm=M(R(2),sum(p.map((c,i)=>M(c,gamma(i,0))))),second=M(R(2),sum(p.map((c,i)=>M(c,gamma(i+2,0)))));
if(str(norm)!=='1/1'||str(second)!=='2/1')throw Error('convolution');
let arr=[];
for(let prior of JSON.parse(input)){let r=prior.R,L=R(prior.source_L[0],T),U=R(prior.source_U[1],T),B=R(prior.otherSpatialPole,T),gap=A(B,N(U)),upper=V(R(2),M(gap,gap)),e=expNeg(r),s=M(e[1],A(A(R(1),R(r)),R(r*r,3))),s2=M(s,s),Ehi=A(R(-1),A(M(A(R(1),R(1,r)),s2),M(R(2),M(s,e[1])))),eps2=V(A(Ehi,N(L)),A(B,N(L))),trace=rootUp(eps2),rows=[];
for(let a of [1,2,3,4,5]){let ex=expNeg(2*a),tailP=M(R(2),sum(p.map((c,i)=>M(c,gamma(i,a))))),tail2=M(R(2),sum(p.map((c,i)=>M(c,A(gamma(i+2,a),N(M(R(a*a),gamma(i,a))))))));
let momLo=A(R(2),N(M(ex[1],tail2))),insideHi=A(R(1),N(M(ex[0],tailP))),m0=A(V(momLo,A(R(1),s2)),N(M(R(a*a),trace))),denom=A(V(A(insideHi,s2),A(R(1),s2)),trace);if(cmp(denom,R(1))>0n)denom=R(1);
if(cmp(m0,R(0))<=0n)throw Error('positive');let lower=V(M(R(2),M(m0,m0)),denom),simple=M(R(2),M(m0,m0));
rows.push({a,tailP:str(tailP),tail2:str(tail2),momentDirectLower:tick(momLo),groundClippedMomentLower:tick(m0),gradientDenomUpper:tick(denom,true),lower:tick(lower),simpleLower:tick(simple)})}
arr.push({r,L:str(L),U:str(U),B:str(B),Ehi:str(Ehi),overlapUpper:str(s),trace:tick(trace,true),gap:tick(gap),upper:tick(upper,true),rows})}
return {norm:str(norm),second:str(second),arr};
};console.log(JSON.stringify(run(input),null,2));
