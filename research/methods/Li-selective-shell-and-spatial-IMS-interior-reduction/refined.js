function spatialRefined(input,oldRows){
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a},q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let d=gcd(a,b);if(!b)throw Error('den');return[a/d,b/d]},A=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),S=(a,b)=>A(a,[-b[0],b[1]]),M=(a,b)=>q(a[0]*b[0],a[1]*b[1]),D=(a,b)=>q(a[0]*b[1],a[1]*b[0]),C=(a,b)=>a[0]*b[1]-b[0]*a[1],str=x=>x.join('/'),tick=x=>{let t=x[0]*10n**12n,n=t/x[1];return[String(n-(t<0n&&t%x[1]!==0n?1n:0n)),String(n+(t>0n&&t%x[1]!==0n?1n:0n))]},min=xs=>xs.reduce((a,b)=>C(a,b)<=0n?a:b),sum=xs=>xs.reduce(A,q(0)),abs=x=>x<0n?-x:x,det=([a,b,c,d,e,f])=>a*d*f+2n*b*c*e-a*e*e-d*c*c-f*b*b;
function assert(v,m){if(!v)throw Error(m)}
let L=q(-7292776419183n,1000000000000n),goal=q(-7492682587325n,1000000000000n),U=q(-7455681657538n,1000000000000n);
let geometry=[[13,20],[13,24],[14,32],[12,20],[20,9],[16,32],[20,40]].map(([R,w])=>{let B=R+w,d=q(15,4*w*w),one=A(S(L,q(3,R)),q(2,R+B)),two=S(q(-9,2),q(6,R)),three=q(-9,R),ext=S(min([one,two,three]),d),inside=A(goal,d);return{R,w,B,delta:str(d),one:str(one),two:str(two),three:str(three),extTick:tick(ext),marginTick:tick(S(ext,goal)),interiorGateTick:tick(inside),passExterior:C(ext,goal)>0n}});
let trial=input[2],old=oldRows[2];assert(trial.basis.length===25&&old.U12==='-7455681657538','prior frozen trial');let norms=[];function root(x){if(x<2n)return x;let a=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let b=(a+x/a)>>1n;if(b>=a)return a;a=b}}
for(let b of trial.basis){let m=b.map(BigInt);m[0]-=40000n;m[3]-=40000n;m[5]-=40000n;assert(m[0]>0n&&m[0]*m[3]-m[1]*m[1]>0n&&det(m)>0n,'A>=.04');let v=det(b.map(x=>2n*BigInt(x)));assert(v>0n,'norm SPD');norms.push(q(10n**27n,v*root(v)))}
let absq=trial.q.map(x=>abs(BigInt(x))),Qsum=absq.reduce((s,v)=>s+v,0n),weighted=sum(norms.map((v,i)=>M(v,q(absq[i])))),N=q(BigInt(old.N[0]),10n**45n);
let tailCoeff=D(M(q(18n*Qsum),weighted),N);
let cutoff=26,w=3,B=29;let exponent=q(cutoff*cutoff,25),ep=q(1),term=q(1);for(let k=1;k<=80;k++){term=D(M(term,exponent),q(k));ep=A(ep,term)}let ptail=D(tailCoeff,ep); // exp positive partial series lower, reciprocal upper
let etaL=q(-7803,1000);assert(C(U,etaL)>0n,'global Li lower');
let delta=q(5,4*w*w),cutU=A(U,D(M(A(delta,S(U,etaL)),ptail),S(q(1),ptail)));assert(C(ptail,q(1))<0n,'positive cut norm');
// Actual uniform partition cost at w=9 is >=3*(3.14)^2/(8*9^2); even its exact worst-case value yields unattainable interior requirement.
let optimisticGate=A(goal,q(3n*314n*314n,8n*9n*9n*10000n));assert(C(cutU,optimisticGate)<0n,'compact cutoff obstruction');
return{geometry,cutoff:{start:cutoff,width:w,ball:B,alpha:'1/25',norms:norms.map(str),Nlower:str(N),tailCoeff:str(tailCoeff),tailProbTick:tick(ptail),tailGlobalLowerTick:tick(etaL),compactUUpperTick:tick(cutU),interiorGateEvenExactPiLowerTick:tick(optimisticGate),strictObstructionMarginTick:tick(S(optimisticGate,cutU))}}
}
const fs=require('fs');const input=JSON.parse(fs.readFileSync(process.argv[2],'utf8')),rows=JSON.parse(fs.readFileSync(process.argv[3],'utf8'));console.log(JSON.stringify(spatialRefined(input,rows),null,2));
