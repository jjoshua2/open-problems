function compactCore(input,old){
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a},q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error('den');let d=gcd(a,b);return[a/d,b/d]},P=s=>q(...s.split('/')),A=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),S=(a,b)=>A(a,[-b[0],b[1]]),M=(a,b)=>q(a[0]*b[0],a[1]*b[1]),D=(a,b)=>q(a[0]*b[1],a[1]*b[0]),C=(a,b)=>a[0]*b[1]-b[0]*a[1],str=x=>x.join('/'),tick=x=>{let t=x[0]*10n**12n,n=t/x[1];return[String(n-(t<0n&&t%x[1]!==0n?1n:0n)),String(n+(t>0n&&t%x[1]!==0n?1n:0n))]},fact=n=>{let v=1n;for(let i=2;i<=n;i++)v*=BigInt(i);return v},sum=v=>v.reduce(A,q(0)),pow=(x,n)=>q(x[0]**BigInt(n),x[1]**BigInt(n));
function assert(v,m){if(!v)throw Error(m)}
function root(x){if(x<2n)return x;let a=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let b=(a+x/a)>>1n;if(b>=a)return a;a=b}}
let scale=10n**18n,sqrtLo=x=>q(root(x[0]*scale*scale/x[1]),scale),sqrtHi=x=>A(sqrtLo(x),q(1,scale)),trial=input[0].basis.map((p,i)=>({p,c:q(BigInt(input[0].q[i]))}));
let coef=Array(10).fill(q(0));for(let a of trial)for(let b of trial){let [i,j,k]=a.p.map((v,t)=>v+b.p[t]),n=5+i+j+k;coef[n]=A(coef[n],M(M(a.c,b.c),S(q(1,(3+j+k)*(1+k)),q(1,(5+j+k)*(3+k)))));}
let norm=sum(coef.map((v,n)=>M(v,q(fact(n),6n**BigInt(n+1)))));assert(str(norm)===old.rows[0].N,'norm source');

let R=5,tailPoly=sum(coef.map((v,n)=>M(v,sum(Array.from({length:n+1},(_,k)=>M(q(fact(n),fact(k)*6n**BigInt(n-k+1)),pow(q(R),k)))))));
let ep=q(1),term=q(1);for(let k=1;k<=180;k++){term=M(term,q(6*R,k));ep=A(ep,term)}let tau=D(D(tailPoly,ep),norm);
let I=P('-7292776419183/1000000000000'),E=P(old.rows[0].E);
assert(C(E,I)>0n,'ion lower');
let U=A(E,D(M(A(S(E,I),q(5,2)),tau),S(q(1),tau)));
let coreU=q(BigInt(tick(U)[1]),10n**12n);
let F=x=>A(S(M(q(10),pow(x,3)),M(q(15),pow(x,4))),M(q(6),pow(x,5)));
const specs=[[[6,7.5],[13.5,11.5],[25,18.2]],[[6,8.1],[14.1,12.4],[26.5,20.1]],[[6,9.8],[15.8,14.6],[30.4,26.7]],[[6,14.1],[20.1,20.3]],[[6,26.6]]];
let rows=[],N=256,multiplicity=0;
for(let l=0;l<specs.length;l++){let end=q(6); for(let [r,w] of specs[l]){
let R=q(Math.round(10*r),10),W=q(Math.round(10*w),10);assert(C(R,end)>=0n,'disjoint');end=A(R,W);
let V=r=>S(D(q(l*(l+1),2),pow(r,2)),D(q(1),r)),vsum=0n;
for(let i=0;i<N;i++){
let x=q(i,N),y=q(i+1,N),m=S(F(y),F(x));assert(m[0]>=0n,'weight');
let a=V(A(R,M(W,x))),b=V(A(R,M(W,y))),v=C(a,b)>0n?a:b;
vsum+=BigInt(tick(M(m,v))[1]);
}
let kin=D(q(5),pow(W,2)),e=A(kin,q(vsum,10n**12n)),total=A(coreU,e),d=S(I,total);assert(d[0]>0n,'strict bound');
rows.push({L:l,R:r,W:w,kineticTick:tick(kin),potentialUpperTick:String(vsum),valenceUpperTick:tick(e)[1],totalUpperTick:tick(total)[1],marginLowerTick:tick(d)[0]});multiplicity+=2*(2*l+1)
}}
let Hnorm=q(fact(12)*3n**13n),loss=q(7n**13n,13),cutCost=D(loss,M(q(2),S(Hnorm,loss))),v5=A(q(-1,72),cutCost),u5=A(coreU,v5),gap5=S(I,u5);
assert(gap5[0]>0n,'L5 pass');multiplicity+=22;
let l6=A(coreU,q(-1,98));assert(C(l6,I)>0n,'L6 nonwin');
return {ionLower:str(I),ionMean:str(E),tailUpperTick:tick(tau)[1],coreUpperTick:tick(U)[1],coreUpperExact:str(U),rows,L5:{uncutNorm:str(Hnorm),lossUpper:str(loss),cutoffCostUpperTick:tick(cutCost)[1],valenceUpperTick:tick(v5)[1],totalUpperTick:tick(u5)[1],marginLowerTick:tick(gap5)[0]},L6UncutCalibration:{valenceEnergy:'-1/98',combinedUpperTick:tick(l6)[1],nonwin:true},radialMultiplets:rows.length+1,physicalStates:multiplicity}
}
if(typeof require!=='undefined'){let fs=require('fs');console.log(JSON.stringify(compactCore(JSON.parse(fs.readFileSync(process.argv[2])),JSON.parse(fs.readFileSync(process.argv[3]))),null,2))}
